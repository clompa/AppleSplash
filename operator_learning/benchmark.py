"""Bounded, full-point GAOT memory/timing gate on existing calibration data."""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import torch

from data import State, fit_statistics, impact_pairs, load_split
from export_dataset import DEFAULT_DATASET
from model import WaterSphereGAOT
from official import REVISION

HERE = Path(__file__).resolve().parent


def check_resolution_inference(weights, statistics, config):
    """Resource/shape check only: these are synthetic, unrelaxed reference lattices.

    No independently simulated fine/coarse teachers are used and no accuracy or
    physical resolution-transfer claim follows from a successful forward call.
    """
    results = []
    for cells in [26, 32]:
        spacing = .32 / cells
        axes = [(np.arange(n) + .5) * spacing for n in [cells, cells // 2, cells]]
        reference = np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1).reshape(-1, 3)
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()
        started = time.monotonic()
        model = WaterSphereGAOT(reference, statistics, config, 'cuda')
        model.load_state_dict(weights)
        model.eval()
        sphere = torch.zeros(1, 13, device='cuda')
        sphere[:, :3] = sphere.new_tensor([.16, .31, .16])
        sphere[:, 6] = 1
        state = State(torch.zeros(1, len(reference), 6, device='cuda'), sphere)
        with torch.inference_mode():
            output = model(state, 0, .02, sphere[:, :3])
        torch.cuda.synchronize()
        results.append({'particles': len(reference), 'output_shape': list(output.water.shape),
                        'graph': model.graph_statistics, 'setup_and_forward_seconds': time.monotonic()-started,
                        'peak_allocated_gib': torch.cuda.max_memory_allocated()/1024**3,
                        'peak_reserved_gib': torch.cuda.max_memory_reserved()/1024**3,
                        'finite': bool(torch.isfinite(output.water).all()),
                        'note': 'Synthetic lattice, resource/shape test; not a teacher accuracy test.'})
        del model, state, output, sphere
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', type=Path, default=DEFAULT_DATASET)
    parser.add_argument('--config', type=Path, default=HERE / 'configs/gaot_minimal_v2.json')
    parser.add_argument('--steps', type=int, default=200)
    parser.add_argument('--max-seconds', type=float, default=180)
    parser.add_argument('--report', type=Path, default=HERE / 'reports/gaot_memory_v2.json')
    parser.add_argument('--resolution-inference', action='store_true',
                        help='Also check synthetic 8,788/16,384-point inference with the same weights')
    args = parser.parse_args()
    if args.steps < 1 or args.max_seconds <= 0 or args.report.exists():
        parser.error('Positive steps/time and a new report path are required')
    if not torch.cuda.is_available():
        parser.error('This resource gate requires the local CUDA GPU')
    torch.set_num_threads(1)  # Leave CPU threads to the dataset queue.
    torch.manual_seed(0)
    config = json.loads(args.config.read_text())
    trajectories = load_split(args.dataset, 'calibration')
    statistics = fit_statistics(trajectories, debug=True)
    model = WaterSphereGAOT(trajectories[0].reference, statistics, config, 'cuda')
    optimizer = torch.optim.AdamW(model.parameters(), lr=config['learning_rate'])
    trajectory, i, j = impact_pairs(trajectories[0])[0]
    current, target = trajectory.state(i, 'cuda'), trajectory.state(j, 'cuda')
    center = torch.tensor(trajectory.initial_center, device='cuda').unsqueeze(0)
    torch.cuda.reset_peak_memory_stats()
    started = time.monotonic()
    completed = 0
    for step in range(args.steps):
        if step and time.monotonic() - started > args.max_seconds:
            break
        optimizer.zero_grad(set_to_none=True)
        prediction = model(current, float(trajectory.time[i]), float(trajectory.time[j] - trajectory.time[i]), center)
        loss, _ = model.loss(prediction, target, lead_time=float(trajectory.time[j] - trajectory.time[i]))
        if not torch.isfinite(loss):
            raise FloatingPointError('Non-finite benchmark loss')
        loss.backward()
        norm = torch.nn.utils.clip_grad_norm_(model.parameters(), config['gradient_clip'], error_if_nonfinite=True)
        optimizer.step()
        torch.cuda.synchronize()
        completed += 1
        if completed == 1 or completed % 50 == 0:
            print(f'{completed}/{args.steps}: loss={loss.item():.5g}, elapsed={time.monotonic()-started:.1f}s', flush=True)
    elapsed = time.monotonic() - started
    result = {'upstream_commit': REVISION, 'torch': torch.__version__,
              'gpu': torch.cuda.get_device_name(), 'precision': 'float32',
              'config': config, 'particles': len(trajectory.reference),
              'graph': model.graph_statistics,
              'parameters': sum(p.numel() for p in model.parameters()),
              'optimizer_steps': completed, 'requested_steps': args.steps,
              'wall_seconds': elapsed, 'seconds_per_step': elapsed / completed,
              'peak_allocated_gib': torch.cuda.max_memory_allocated() / 1024**3,
              'peak_reserved_gib': torch.cuda.max_memory_reserved() / 1024**3,
              'final_loss': loss.item(), 'last_unclipped_gradient_norm': norm.item(),
              'note': 'Repeated calibration pair; this is a resource check, not generalization.'}
    result['passed'] = completed == args.steps and result['peak_reserved_gib'] < 6.5
    if args.resolution_inference:
        weights = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
        del model, optimizer, current, target, prediction, loss, center
        result['resolution_inference'] = check_resolution_inference(weights, statistics, config)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2), flush=True)
    if not result['passed']:
        raise SystemExit('Resource gate did not pass; inspect the report')


if __name__ == '__main__':
    main()
