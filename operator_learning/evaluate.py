"""Evaluate a checkpoint with explicit direct, teacher-forced or autonomous inputs.

Each result keeps its actual physical time. Rollout failures are recorded rather
than repaired using the teacher. These basic metrics are not a fluid-validity proof.
"""
import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
import torch

from data import State, load_split
from export_dataset import DEFAULT_DATASET
from model import WaterSphereGAOT
from official import REVISION
from physics import PhysicsDiagnostics


def state_metrics(prediction, target, reference=None):
    def rmse(error):
        # A diverging but still finite FP32 rollout should produce a usable error
        # report, rather than overflowing the metric itself.
        return float(torch.sqrt((error.double()**2).sum(dim=-1).mean()))
    q, target_q = prediction.sphere[:, 6:10], target.sphere[:, 6:10]
    dot = (q * target_q).sum(-1).abs().clamp(0, 1)
    result = {
        'water_position_rmse_m': rmse(prediction.water[..., :3] - target.water[..., :3]),
        'water_velocity_rmse_m_s': rmse(prediction.water[..., 3:] - target.water[..., 3:]),
        'sphere_center_error_m': rmse(prediction.sphere[:, :3] - target.sphere[:, :3]),
        'sphere_velocity_error_m_s': rmse(prediction.sphere[:, 3:6] - target.sphere[:, 3:6]),
        'sphere_rotation_error_rad': float((2 * torch.acos(dot)).mean()),
        'sphere_omega_error_rad_s': rmse(prediction.sphere[:, 10:] - target.sphere[:, 10:])}
    if reference is not None:
        x = reference[None] + prediction.water[..., :3]
        outside = ((x < 0) | (x > x.new_tensor([.32, .40, .32]))).any(dim=-1)
        result['water_outside_tank_fraction'] = float(outside.float().mean())
    return result


def average_metrics(rows):
    return {key: float(np.mean([row[key] for row in rows])) for key in rows[0]}


def evaluate_trajectory(model, trajectory, mode='rollout', lead_steps=2, max_time=4.0,
                        prediction_file=None, physics=None):
    if mode not in ['rollout', 'direct', 'teacher-forced'] or lead_steps < 1:
        raise ValueError('Unknown inference mode or nonpositive lead')
    if not math.isfinite(max_time) or max_time <= 0 or max_time > trajectory.time[-1] + 1e-8:
        raise ValueError('Evaluation horizon must lie within the recorded trajectory')
    device = model.q.device
    center = torch.tensor(trajectory.initial_center, device=device).unsqueeze(0)
    reference = torch.tensor(np.array(trajectory.reference), dtype=torch.float32, device=device)
    last = int(np.searchsorted(trajectory.time, max_time + 1e-8, side='right')) - 1
    if last < 1:
        raise ValueError('Evaluation horizon must include at least one saved transition')
    indices = list(range(0, last + 1, lead_steps))
    if indices[-1] != last:
        indices.append(last)
    predictions = []
    body_predictions = []
    rows = []
    failure = None
    started = time.monotonic()
    was_training = model.training
    model.eval()
    with torch.inference_mode():
        initial = trajectory.state(0, device)
        current = initial
        for previous, index in zip(indices, indices[1:]):
            start = 0 if mode == 'direct' else previous
            if mode == 'direct':
                current = initial
            elif mode == 'teacher-forced':
                current = trajectory.state(start, device)
            try:
                prediction = model(current, float(trajectory.time[start]),
                                   float(trajectory.time[index] - trajectory.time[start]), center)
            except FloatingPointError as error:
                failure = {'frame': index, 'time': float(trajectory.time[index]), 'reason': str(error)}
                break
            target = trajectory.state(index, device)
            rows.append({'time': float(trajectory.time[index]), **state_metrics(prediction, target, reference)})
            if physics is not None:
                q = np.asarray(trajectory.reference)
                predicted_water = prediction.water[0].cpu().numpy()
                teacher_water = np.asarray(trajectory.water[index])
                measured = physics.measure(q+predicted_water[:, :3], predicted_water[:, 3:],
                                           prediction.sphere[0].cpu().numpy())
                teacher = physics.measure(q+teacher_water[:, :3], teacher_water[:, 3:], trajectory.sphere[index])
                rows[-1].update({'predicted_' + key: value for key, value in measured.items()})
                rows[-1].update({'teacher_' + key: value for key, value in teacher.items()})
                rows[-1].update(physics.grid_metrics(q+predicted_water[:, :3], predicted_water[:, 3:],
                                                     q+teacher_water[:, :3], teacher_water[:, 3:]))
            if prediction_file is not None:
                predictions.append(prediction.water[0].cpu().numpy())
                body_predictions.append(prediction.sphere[0].cpu().numpy())
            if mode == 'rollout':
                current = prediction  # The only feedback source in autonomous mode.
        if device.type == 'cuda':
            torch.cuda.synchronize()
    model.train(was_training)
    result = {'case': trajectory.case['id'], 'split': trajectory.case['split'],
              'mode': mode, 'lead_steps': lead_steps, 'requested_horizon': max_time,
              'completed': failure is None and len(rows) == len(indices) - 1,
              'failure': failure, 'wall_seconds': time.monotonic() - started,
              'frames': rows,
              'note': 'Euclidean vector RMSE; saved-time errors, no phase alignment or teacher resets.'}
    if rows:
        result['mean'] = average_metrics([{k: v for k, v in r.items() if k != 'time'} for r in rows])
        result['final'] = rows[-1]
        # Whole-trajectory averages can hide impact errors behind quiet frames.
        # These fixed windows are reporting bins, not inferred contact times.
        result['time_windows'] = {}
        for name, lower, upper in [('early', 0, .16), ('impact', .16, 1.0),
                                    ('relaxation', 1.0, float('inf'))]:
            selected = [r for r in rows if lower <= r['time'] < upper]
            if selected:
                result['time_windows'][name] = {
                    'frames': len(selected),
                    'mean': average_metrics([{k: v for k, v in r.items() if k != 'time'} for r in selected])}
    if prediction_file is not None:
        # Optional artifact for plotting; does not duplicate the teacher arrays.
        np.savez(prediction_file, time=np.array([r['time'] for r in rows]),
                 water=np.asarray(predictions), sphere=np.asarray(body_predictions), reference=np.asarray(trajectory.reference),
                 case=trajectory.case['id'], mode=mode, lead_steps=lead_steps)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('--dataset', type=Path, default=DEFAULT_DATASET)
    parser.add_argument('--split', choices=['calibration', 'train', 'validation', 'test'], default='validation')
    parser.add_argument('--mode', choices=['direct', 'rollout', 'teacher-forced'], default='rollout')
    parser.add_argument('--lead-steps', type=int, default=2)
    parser.add_argument('--max-time', type=float, default=4)
    parser.add_argument('--report', type=Path, required=True)
    parser.add_argument('--save-predictions', action='store_true')
    parser.add_argument('--physics', action='store_true', help='Also measure energy and convex physical-mesh intrusion')
    args = parser.parse_args()
    if args.report.exists():
        parser.error('Refusing to overwrite an evaluation report')
    torch.set_num_threads(1)
    # Load only our own local checkpoints; they include optimizer/RNG metadata.
    checkpoint = torch.load(args.checkpoint, map_location='cpu', weights_only=False)
    if checkpoint['upstream_commit'] != REVISION:
        parser.error('Checkpoint came from a different GAOT revision')
    if checkpoint['mode'] != 'train' and args.split != 'calibration':
        parser.error('Debug/calibration weights cannot be presented as final trained weights')
    trajectories = load_split(args.dataset, args.split)
    if any(t.metadata['campaign'] != checkpoint['campaign'] for t in trajectories):
        parser.error('Checkpoint and evaluation campaign differ')
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    started = time.monotonic()
    model = WaterSphereGAOT(trajectories[0].reference, checkpoint['statistics'], checkpoint['config'], device)
    model.load_state_dict(checkpoint['model'])
    setup_seconds = time.monotonic() - started
    args.report.parent.mkdir(parents=True, exist_ok=True)
    results = []
    physics = PhysicsDiagnostics.load(args.dataset) if args.physics else None
    for trajectory in trajectories:
        output = args.report.parent / f'{args.report.stem}_{trajectory.case["id"]}.npz' if args.save_predictions else None
        results.append(evaluate_trajectory(model, trajectory, args.mode, args.lead_steps, args.max_time, output, physics))
        print(f'{trajectory.case["id"]}: completed={results[-1]["completed"]}', flush=True)
    args.report.write_text(json.dumps({'checkpoint': str(args.checkpoint.resolve()),
                                     'graph_and_model_setup_seconds': setup_seconds,
                                     'results': results}, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
