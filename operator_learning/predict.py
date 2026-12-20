"""Predict a new sphere drop without loading any future teacher frames.

Inputs are a local checkpoint, the shared prepared water state, and release x/z/gap.
The output is a particle-state NPZ plus a readable numerical/physical diagnostic log.
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np
import torch

from data import State
from export_dataset import DEFAULT_DATASET
from model import WaterSphereGAOT
from official import REVISION
from physics import PhysicsDiagnostics, file_hash
from prepare_minimal_suite import MINIMAL_SUITE


def initial_state(saved, center, device):
    rows = saved['particles']
    if [p['id'] for p in rows] != list(range(len(rows))):
        raise ValueError('Prepared water IDs must be complete and ordered')
    reference = np.asarray([p['position'] for p in rows], dtype=np.float64)
    velocity = np.asarray([p['velocity'] for p in rows], dtype=np.float32)
    if (reference.shape != (len(rows), 3) or velocity.shape != reference.shape or
            not np.isfinite(reference).all() or not np.isfinite(velocity).all()):
        raise ValueError('Invalid initial physical water state')
    water = torch.cat([torch.zeros(1, len(rows), 3, device=device),
                       torch.tensor(velocity, device=device).unsqueeze(0)], dim=-1)
    sphere = torch.zeros(1, 13, device=device)
    sphere[:, :3] = torch.tensor(center, device=device)
    sphere[:, 6] = 1  # wxyz identity; both initial rigid velocities are zero.
    return reference, State(water, sphere)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('checkpoint', type=Path)
    parser.add_argument('--water-state', type=Path, default=MINIMAL_SUITE / 'water_states/train.json')
    parser.add_argument('--manifest', type=Path, default=DEFAULT_DATASET / 'manifest.json')
    parser.add_argument('--x', type=float, required=True)
    parser.add_argument('--z', type=float, required=True)
    parser.add_argument('--gap', type=float, required=True)
    parser.add_argument('--duration', type=float, default=4)
    parser.add_argument('--lead', type=float, default=.04)
    parser.add_argument('--mode', choices=['direct', 'rollout'], default='rollout')
    parser.add_argument('--max-seconds', type=float, default=180)
    parser.add_argument('--allow-debug', action='store_true')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.suffix != '.npz' or args.output.exists() or args.output.with_suffix('.json').exists():
        parser.error('Choose a new .npz output and JSON sidecar path')
    if not (.10 <= args.x <= .22 and .10 <= args.z <= .22 and .02 <= args.gap <= .10):
        parser.error('This prototype supports the trained release envelope only')
    if (not np.isfinite(args.lead) or args.lead < .02 or not np.isfinite(args.duration) or
            args.duration <= 0 or args.duration > 4 or
            abs(args.duration / args.lead - round(args.duration / args.lead)) > 1e-8 or
            args.max_seconds <= 0):
        parser.error('Use a positive horizon <=4 s, a lead >=0.02 s dividing it, and a positive timeout')
    manifest = json.loads(args.manifest.read_text())
    if file_hash(args.water_state) != manifest['water_states']['train']['sha256']:
        parser.error('Use the exact pinned main-resolution input; real resolution studies are separate')
    checkpoint = torch.load(args.checkpoint, map_location='cpu', weights_only=False)
    if checkpoint['upstream_commit'] != REVISION or checkpoint['campaign'] != manifest['campaign']:
        parser.error('Checkpoint, upstream revision and campaign must match')
    if checkpoint['mode'] != 'train':
        if not args.allow_debug:
            parser.error('Calibration debug weights require --allow-debug and do not establish generalization')
        if args.duration > checkpoint.get('debug_duration', .5) + 1e-8:
            parser.error('Keep debug prediction within its short training horizon')
    saved = json.loads(args.water_state.read_text())
    if saved['schema_version'] != 1 or saved['dimension'] != 3:
        parser.error('Expected a 3D physical water state')
    center = [args.x, saved['settings']['block_max'][1] + .05 + args.gap, args.z]
    torch.set_num_threads(1)
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    reference, initial = initial_state(saved, center, device)
    started = time.monotonic()
    model = WaterSphereGAOT(reference, checkpoint['statistics'], checkpoint['config'], device)
    model.load_state_dict(checkpoint['model'])
    model.eval()
    setup_seconds = time.monotonic() - started
    physics = PhysicsDiagnostics.load(args.manifest.parent) if (args.manifest.parent / 'physics.json').exists() else None
    initial_center = torch.tensor(center, device=device).unsqueeze(0)
    times, water, bodies, diagnostics = [0.0], [initial.water[0].cpu().numpy()], [initial.sphere[0].cpu().numpy()], []
    current, failure = initial, None
    started = time.monotonic()
    with torch.inference_mode():
        for index in range(1, round(args.duration / args.lead) + 1):
            target_time = index * args.lead
            if time.monotonic() - started > args.max_seconds:
                failure = {'time': target_time, 'reason': 'prediction wall-time limit'}
                break
            start = 0.0 if args.mode == 'direct' else (index - 1) * args.lead
            source = initial if args.mode == 'direct' else current
            try:
                current = model(source, start, target_time-start, initial_center)
            except FloatingPointError as error:
                failure = {'time': target_time, 'reason': str(error)}
                break
            times.append(target_time)
            water.append(current.water[0].cpu().numpy())
            bodies.append(current.sphere[0].cpu().numpy())
            positions = reference + water[-1][:, :3]
            outside = np.any((positions < 0) | (positions > [.32, .4, .32]), axis=1)
            values = {'time': target_time, 'water_outside_tank_fraction': float(outside.mean())}
            if physics is not None:
                values.update(physics.measure(positions, water[-1][:, 3:], bodies[-1]))
            diagnostics.append(values)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.output, time=times, reference=reference, water=np.asarray(water), sphere=np.asarray(bodies),
             case='new_drop', mode=args.mode, lead_steps=args.lead/.02)
    summary = {'checkpoint': str(args.checkpoint.resolve()), 'training_mode': checkpoint['mode'],
               'release_center_m': center, 'mode': args.mode, 'lead_s': args.lead,
               'completed_numerically': failure is None, 'failure': failure,
               'model_setup_seconds': setup_seconds, 'prediction_seconds': time.monotonic()-started,
               'frames': diagnostics, 'water_state_sha256': file_hash(args.water_state),
               'note': 'No future teacher frames were loaded. Numerical completion is not physical validation.'}
    args.output.with_suffix('.json').write_text(json.dumps(summary, indent=2, allow_nan=False) + '\n')
    print(f'Saved {len(times)} states to {args.output}; completed={failure is None}', flush=True)
    if failure is not None:
        raise SystemExit('Prediction failed; valid prefix and diagnostic reason were preserved')


if __name__ == '__main__':
    main()
