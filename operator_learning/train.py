"""A deliberately small GAOT training loop. Default mode is calibration overfit.

Debug weights/statistics are isolated. Final training requires all 12 training and
3 validation exports, starts afresh unless --resume is explicit, and never reads test.
"""
import argparse
import json
import math
import re
import shutil
import time
from pathlib import Path

import numpy as np
import torch

from data import PairSampler, fit_statistics, impact_pairs, load_split
from evaluate import average_metrics, evaluate_trajectory, state_metrics
from export_dataset import DEFAULT_DATASET
from model import WaterSphereGAOT
from official import REVISION
from physics import PhysicsDiagnostics

HERE = Path(__file__).resolve().parent


def pair_lead(pair):
    trajectory, i, j = pair
    return float(trajectory.time[j] - trajectory.time[i])


def predict_pair(model, pair):
    trajectory, i, j = pair
    device = model.q.device
    current = trajectory.state(i, device)
    target = trajectory.state(j, device)
    center = torch.tensor(trajectory.initial_center, device=device).unsqueeze(0)
    prediction = model(current, float(trajectory.time[i]),
                       float(trajectory.time[j] - trajectory.time[i]), center)
    return prediction, target


def validate_pairs(model, pairs):
    model.eval()
    losses, metrics = [], []
    with torch.inference_mode():
        for pair in pairs:
            prediction, target = predict_pair(model, pair)
            loss, _ = model.loss(prediction, target, lead_time=pair_lead(pair))
            losses.append(loss.item())
            metrics.append(state_metrics(prediction, target))
    model.train()
    return {'loss': float(np.mean(losses)), **average_metrics(metrics)}


def persistence_metrics(model, pairs):
    """An independent control, also valid when resuming an already trained model."""
    losses, metrics = [], []
    with torch.inference_mode():
        for trajectory, i, j in pairs:
            current = trajectory.state(i, model.q.device)
            target = trajectory.state(j, model.q.device)
            loss, _ = model.loss(current, target, lead_time=float(trajectory.time[j] - trajectory.time[i]))
            losses.append(loss.item())
            metrics.append(state_metrics(current, target))
    return {'loss': float(np.mean(losses)), **average_metrics(metrics)}


def validation_pairs(trajectories):
    indices = [(0, 1), (4, 8), (5, 9), (10, 12), (20, 24), (50, 58),
               (100, 108), (150, 158), (0, 50), (0, 100), (0, 200)]
    return [(t, i, j) for t in trajectories for i, j in indices if j < len(t.time)]


def water_score(metrics, persistence):
    """Worst relative water error; rigid improvement cannot hide stagnant water.

    One is persistence. Both water position and velocity must improve before
    this score falls below one. This selects a checkpoint, not the training loss.
    """
    keys = ['water_position_rmse_m', 'water_velocity_rmse_m_s']
    return max(metrics[key] / max(persistence[key], 1e-12) for key in keys)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', type=Path, default=DEFAULT_DATASET)
    parser.add_argument('--config', type=Path, default=HERE / 'configs/gaot_minimal_v2.json')
    parser.add_argument('--mode', choices=['overfit', 'trajectory', 'train'], default='overfit')
    parser.add_argument('--run-name', required=True)
    parser.add_argument('--steps', type=int)
    parser.add_argument('--debug-lead-steps', type=int, default=4,
                        help='Overfit lead in saved intervals; 1 is the simplest transition, 4 crosses impact')
    parser.add_argument('--debug-duration', type=float, default=.5,
                        help='Explicit short horizon for calibration trajectory mode only')
    parser.add_argument('--pair-policy', choices=['fixed', 'initial', 'all2all'], default='fixed',
                        help='Trajectory debug curriculum; final training always uses all2all')
    parser.add_argument('--max-seconds', type=float, default=600)
    continuation = parser.add_mutually_exclusive_group()
    continuation.add_argument('--resume', type=Path, help='Continue optimizer/RNG and the original total-step schedule')
    continuation.add_argument('--initialize-from', type=Path, help='Start a new optimization schedule from compatible learned weights')
    args = parser.parse_args()
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', args.run_name):
        parser.error('Use a simple unique run name')
    config = json.loads(args.config.read_text())
    steps = args.steps if args.steps is not None else (config['steps'] if args.mode == 'train' else 2000)
    if steps < 1 or args.max_seconds <= 0:
        parser.error('Positive steps and wall-time limit required')
    frequency = config['validate_every'] if args.mode == 'train' else config.get('debug_validate_every', 100)
    warmup = config.get('warmup_steps', max(1, int(.05 * steps)))
    snapshot_every = config.get('checkpoint_every', 0)
    if frequency < 1 or warmup < 1 or snapshot_every < 0:
        parser.error('Validation/warmup intervals must be positive; checkpoint interval cannot be negative')
    torch.set_num_threads(1)
    torch.manual_seed(config['seed'])
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    pair_policy = 'all2all' if args.mode == 'train' else ('fixed' if args.mode == 'overfit' else args.pair_policy)
    training = load_split(args.dataset, 'train' if args.mode == 'train' else 'calibration')
    if args.mode != 'train':
        training = training[:1]
        if args.mode == 'overfit':
            fixed_pairs = impact_pairs(training[0], args.debug_lead_steps)
        else:
            if (not math.isfinite(args.debug_duration) or args.debug_duration <= 0 or
                    args.debug_duration > training[0].time[-1] + 1e-8 or
                    abs(args.debug_duration / .02 - round(args.debug_duration / .02)) > 1e-8):
                parser.error('Debug duration must be a positive saved-frame multiple within the recording')
            trajectory = training[0]
            count = int(np.searchsorted(trajectory.time, args.debug_duration + 1e-8, side='right'))
            # Deliberate debug-only view. Final training retains the entire 4 s;
            # maximum prediction lag must never silently truncate the real dataset.
            trajectory.time = trajectory.time[:count]
            trajectory.water = trajectory.water[:count]
            trajectory.sphere = trajectory.sphere[:count]
            config['time_scale_s'] = args.debug_duration
            if pair_policy == 'fixed':
                if args.debug_lead_steps < 1 or args.debug_lead_steps >= count:
                    parser.error('Debug lead must fit within the debug trajectory')
                fixed_pairs = [(trajectory, i, i + args.debug_lead_steps)
                               for i in range(count - args.debug_lead_steps)]
            elif pair_policy == 'initial':
                fixed_pairs = [(trajectory, 0, j) for j in range(1, count)]
            else:
                fixed_pairs = validation_pairs(training) + [(trajectory, 0, count - 1)]
    else:
        validation = load_split(args.dataset, 'validation')
        if len(training) != 12 or len(validation) != 3:
            parser.error('Final v2 training requires all 12 train + 3 validation exports')
        for key in ['campaign', 'water_sha256', 'teacher_source_sha256', 'fixed_dt', 'duration']:
            if any(t.metadata[key] != training[0].metadata[key] for t in validation):
                parser.error('Training/validation teacher policies differ')
        fixed_pairs = validation_pairs(validation)
    training_pairs = validation_pairs(training) if args.mode == 'train' and config.get('measure_training_pairs', False) else []
    statistics = fit_statistics(training, debug=args.mode != 'train')
    model = WaterSphereGAOT(training[0].reference, statistics, config, device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=config['learning_rate'], weight_decay=config['weight_decay'])
    sampler = PairSampler(training, config['seed'])
    start_step, best_loss = 0, float('inf')
    parent_checkpoint = args.resume or args.initialize_from
    if args.initialize_from:
        previous = torch.load(args.initialize_from, map_location=device, weights_only=False)
        optimization_keys = {'seed', 'steps', 'learning_rate', 'weight_decay', 'validate_every',
                             'rollout_every', 'geometry_cache_size', 'warmup_steps',
                             'debug_validate_every', 'checkpoint_every', 'measure_training_pairs'}
        old_model_config = {k: v for k, v in previous['config'].items() if k not in optimization_keys}
        new_model_config = {k: v for k, v in config.items() if k not in optimization_keys}
        if (previous['mode'] != args.mode or old_model_config != new_model_config or
                previous['statistics'] != statistics or previous['upstream_commit'] != REVISION or
                previous['campaign'] != training[0].metadata['campaign']):
            parser.error('Weight initialization requires the same model, mode, campaign and training normalization')
        model.load_state_dict(previous['model'])
    if args.resume:
        previous = torch.load(args.resume, map_location=device, weights_only=False)
        if (previous['mode'] != args.mode or previous['config'] != config or
                previous['statistics'] != statistics or previous['upstream_commit'] != REVISION):
            parser.error('Resume requires identical mode/config/training normalization and upstream revision')
        if previous['planned_steps'] != steps:
            parser.error('Resume keeps the original step budget / learning-rate schedule')
        if previous.get('debug_lead_steps', 4) != args.debug_lead_steps:
            parser.error('Resume keeps the original debug temporal pairs')
        if args.mode == 'trajectory' and previous.get('debug_duration') != args.debug_duration:
            parser.error('Resume keeps the original debug trajectory horizon')
        old_policy = previous.get('pair_policy', 'fixed' if args.mode == 'overfit' else 'all2all')
        if old_policy != pair_policy:
            parser.error('Resume keeps the original temporal pair policy')
        model.load_state_dict(previous['model'])
        optimizer.load_state_dict(previous['optimizer'])
        sampler.rng.bit_generator.state = previous['sampler_rng']
        torch.set_rng_state(previous['torch_rng'].cpu())
        if device == 'cuda':
            torch.cuda.set_rng_state(previous['cuda_rng'].cpu())
        start_step, best_loss = previous['step'], previous['best_loss']
    run = HERE / 'checkpoints' / args.run_name
    run.mkdir(parents=True, exist_ok=False)
    (run / 'config.json').write_text(json.dumps(config, indent=2) + '\n')
    (run / 'statistics.json').write_text(json.dumps(statistics, indent=2) + '\n')
    (run / 'geometry.json').write_text(json.dumps(model.graph_statistics, indent=2) + '\n')
    (run / 'fixed_pairs.json').write_text(json.dumps({
        'role': 'validation' if args.mode == 'train' else 'calibration_training_debug',
        'pairs': [{'case': t.case['id'], 'source_frame': i, 'target_frame': j,
                   'lead_time': float(t.time[j] - t.time[i])} for t, i, j in fixed_pairs]}, indent=2) + '\n')
    source = run / 'source'
    source.mkdir()
    for path in HERE.iterdir():
        if path.suffix in ['.py', '.sh', '.md', '.txt']:
            shutil.copy2(path, source / path.name)
    shutil.copy2(args.dataset / 'manifest.json', run / 'dataset_manifest.json')
    baseline = validate_pairs(model, fixed_pairs)
    persistence = persistence_metrics(model, fixed_pairs)
    (run / 'baseline.json').write_text(json.dumps({'initial': baseline, 'persistence': persistence}, indent=2) + '\n')
    if training_pairs:
        (run / 'training_pairs.json').write_text(json.dumps({
            'role': 'training_diagnostic',
            'pairs': [{'case': t.case['id'], 'source_frame': i, 'target_frame': j}
                      for t, i, j in training_pairs]}, indent=2) + '\n')
        (run / 'training_baseline.json').write_text(json.dumps({
            'initial': validate_pairs(model, training_pairs),
            'persistence': persistence_metrics(model, training_pairs)}, indent=2) + '\n')
    # best.pt selects within this run/continuation segment. The parent run keeps
    # its own best checkpoint. Starting from a finite baseline also makes an early
    # wall-time stop reportable before the first periodic validation.
    best_loss = baseline['loss']
    best_water_score = water_score(baseline, persistence)
    best_rollout_score = None
    initial_rollout_score = None
    physics = PhysicsDiagnostics.load(args.dataset) if args.mode == 'train' else None
    print(f'Initial fixed-pair metrics: {baseline}', flush=True)
    started = time.monotonic()
    step = start_step
    history = (run / 'history.jsonl').open('x')

    def save(name):
        payload = {'upstream_commit': REVISION, 'mode': args.mode, 'config': config,
                   'campaign': training[0].metadata['campaign'], 'statistics': statistics,
                   'model': model.state_dict(), 'optimizer': optimizer.state_dict(),
                   'step': step, 'planned_steps': steps, 'best_loss': best_loss,
                   'best_water_score': best_water_score,
                   'debug_lead_steps': args.debug_lead_steps,
                   'debug_duration': args.debug_duration,
                   'pair_policy': pair_policy,
                   'best_rollout_position_score_m': best_rollout_score,
                   'initial_rollout_position_score_m': initial_rollout_score,
                   'parent_checkpoint': str(parent_checkpoint.resolve()) if parent_checkpoint else None,
                   'sampler_rng': sampler.rng.bit_generator.state,
                   'torch_rng': torch.get_rng_state(),
                   'cuda_rng': torch.cuda.get_rng_state() if device == 'cuda' else None}
        temporary = run / (name + '.tmp')
        torch.save(payload, temporary)
        temporary.replace(run / (name + '.pt'))

    save('best')
    save('best_water')
    if args.mode == 'train':
        # Fresh zero-head weights give persistence. A continuation instead starts
        # from its parent checkpoint. Keep both separate from this run's updates.
        initial_rollouts = [evaluate_trajectory(model, t, lead_steps=2, physics=physics) for t in validation]
        (run / 'initial_validation_rollout.json').write_text(json.dumps(initial_rollouts, indent=2, allow_nan=False) + '\n')
        if all(r['completed'] for r in initial_rollouts):
            initial_rollout_score = float(np.mean([r['mean']['water_position_rmse_m'] +
                                                  r['mean']['sphere_center_error_m'] for r in initial_rollouts]))
        save('initial')
    try:
        for index in range(start_step, steps):
            if time.monotonic() - started > args.max_seconds:
                print('Wall-time budget reached; preserving a resumable checkpoint.', flush=True)
                break
            step = index + 1
            fraction = max(0.0, (step - warmup) / max(1, steps - warmup))
            multiplier = step / warmup if step <= warmup else .1 + .9 * .5 * (1 + math.cos(math.pi * fraction))
            for group in optimizer.param_groups:
                group['lr'] = config['learning_rate'] * multiplier
            if args.mode == 'overfit':
                pair = fixed_pairs[index % len(fixed_pairs)]
            elif args.mode == 'trajectory' and pair_policy in ['fixed', 'initial']:
                pair = fixed_pairs[int(sampler.rng.integers(len(fixed_pairs)))]
            else:
                pair = sampler.sample()
            optimizer.zero_grad(set_to_none=True)
            prediction, target = predict_pair(model, pair)
            loss, blocks = model.loss(prediction, target, lead_time=pair_lead(pair))
            if not torch.isfinite(loss):
                raise FloatingPointError('Non-finite training loss')
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), config['gradient_clip'], error_if_nonfinite=True)
            optimizer.step()
            if step % frequency == 0 or step == steps:
                metrics = validate_pairs(model, fixed_pairs)
                score = water_score(metrics, persistence)
                record = {'step': step, 'seconds': time.monotonic() - started, 'validation': metrics,
                          'learning_rate': optimizer.param_groups[0]['lr'], 'water_score': score,
                          'evaluation_role': 'held_out_validation' if args.mode == 'train' else 'calibration_training_fit',
                          'last_train_blocks': {k: v.item() for k, v in blocks.items()}}
                if training_pairs:
                    # The same frame-pair patterns on train and validation reveal
                    # fitting versus generalization problems. These add no updates.
                    record['training'] = validate_pairs(model, training_pairs)
                history.write(json.dumps(record, allow_nan=False) + '\n')
                history.flush()
                # A small atomic status file is convenient while the long job runs.
                temporary = run / 'progress.json.tmp'
                temporary.write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')
                temporary.replace(run / 'progress.json')
                print(f'Step {step}: fixed-pair loss={metrics["loss"]:.6g}, '
                      f'water={metrics["water_position_rmse_m"]*1000:.3f} mm, '
                      f'water velocity={metrics["water_velocity_rmse_m_s"]:.5f} m/s, '
                      f'sphere={metrics["sphere_center_error_m"]*1000:.3f} mm, '
                      f'water/persistence={score:.4f}, elapsed={record["seconds"]/3600:.3f} h', flush=True)
                if training_pairs:
                    fitted = record['training']
                    print(f'  Matched training pairs: water={fitted["water_position_rmse_m"]*1000:.3f} mm, '
                          f'water velocity={fitted["water_velocity_rmse_m_s"]:.5f} m/s', flush=True)
                if metrics['loss'] < best_loss:
                    best_loss = metrics['loss']
                    save('best')
                if score < best_water_score:
                    best_water_score = score
                    save('best_water')
                save('last')
            # Optional sparse snapshots bound storage for unattended debug runs.
            if snapshot_every and step % snapshot_every == 0:
                save(f'step_{step:06d}')
            if args.mode == 'train' and step % config['rollout_every'] == 0:
                rollouts = [evaluate_trajectory(model, t, lead_steps=2, physics=physics) for t in validation]
                (run / f'validation_rollout_{step:06d}.json').write_text(json.dumps(rollouts, indent=2, allow_nan=False) + '\n')
                save(f'step_{step:06d}')
                if all(r['completed'] for r in rollouts):
                    score = float(np.mean([r['mean']['water_position_rmse_m'] +
                                           r['mean']['sphere_center_error_m'] for r in rollouts]))
                    if best_rollout_score is None or score < best_rollout_score:
                        best_rollout_score = score
                        save('best_rollout')
    finally:
        history.close()
        save('last')
    final = validate_pairs(model, fixed_pairs)
    result = {'mode': args.mode, 'pair_policy': pair_policy, 'debug_lead_steps': args.debug_lead_steps,
              'phase': 'resume' if args.resume else ('fine_tune' if args.initialize_from else 'fresh'),
              'parent_checkpoint': str(parent_checkpoint.resolve()) if parent_checkpoint else None,
              'steps': step, 'planned_steps': steps, 'wall_seconds': time.monotonic() - started,
              'initial': baseline, 'persistence': persistence, 'final': final, 'best_loss': best_loss,
              'best_water_score': best_water_score,
              'best_rollout_position_score_m': best_rollout_score,
              'initial_rollout_position_score_m': initial_rollout_score,
              'completed_budget': step == steps, 'device': device}
    if args.mode != 'train':
        # A large rigid-body improvement alone must not certify water learning.
        result['water_beats_persistence'] = (
            final['water_position_rmse_m'] < .9 * persistence['water_position_rmse_m'] and
            final['water_velocity_rmse_m_s'] < .9 * persistence['water_velocity_rmse_m_s'])
        result['passed'] = (result['water_beats_persistence'] and
                            final['loss'] < .05 * persistence['loss'] and
                            final['water_position_rmse_m'] < .25 * training[0].metadata['spacing'] and
                            final['sphere_center_error_m'] < .001)
        result['note'] = 'Calibration debug fit only; do not use these weights or statistics for final training.'
    (run / 'result.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps(result, indent=2), flush=True)
    if args.mode != 'train' and not result['passed']:
        raise SystemExit('Overfit gate not passed; inspect result.json before scaling training.')


if __name__ == '__main__':
    main()
