"""Generate sphere-drop configs and immutable split manifests; never launch simulations."""
import argparse
import hashlib
import itertools
import json
import math
import random
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / 'experiments/3d/object_baseline/01_object_sphere_light_drop.json'
COUNTS = {'coarse': 26, 'train': 28, 'fine': 32}


def scene(position, gap, resolution='train', duration=8.0, dt=0.0005):
    c = json.loads(BASE.read_text())
    n = COUNTS[resolution]
    spacing = 0.32 / n
    c['scene']['tank']['max'] = [0.32, 0.40, 0.32]
    c['scene']['fluid_block']['max'] = [0.32, 0.16, 0.32]
    c['scene']['objects'][0]['position'] = [position[0], 0.16 + 0.05 + gap, position[1]]
    # Resolved per config at write time; source configs remain relocatable.
    c['scene']['objects'][0]['asset'] = str(ROOT / 'assets/runtime/sphere/metadata.json')
    c['sampling'] = {'particle_spacing': spacing, 'expected_particle_count': n * (n // 2) * n}
    c['kernel']['support_radius'] = 2 * spacing
    c['boundaries']['sample_spacing'] = spacing
    c['time'].update(duration=duration, initial_dt=dt, max_dt=dt, adaptive=False)
    c['output'].update(frame_interval=0.02, write_frames=True)
    # Safety cutoff, NOT a collision wall. V1 learning data require zero removals.
    c['particle_removal'] = {'enabled': True, 'min': [-0.25, -0.5, -0.25],
                             'max': [0.57, 1.0, 0.57]}
    return c


def generate(destination, mode, seed=20261212, duration=8.0, campaign='gaot8s_rm1',
             split_counts=None, resolution_test_count=None, dt=0.0005):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]*', campaign):
        raise ValueError('campaign must be a valid experiment-ID prefix')
    if destination.exists():
        raise ValueError(f'Refusing existing destination: {destination}')
    if not math.isfinite(duration) or duration <= 0:
        raise ValueError('duration must be finite and positive')
    if abs(duration / 0.02 - round(duration / 0.02)) > 1e-8:
        raise ValueError('duration must be a multiple of the saved-frame interval 0.02')
    if not math.isfinite(dt) or dt <= 0 or abs(0.02 / dt - round(0.02 / dt)) > 1e-8:
        raise ValueError('fixed dt must divide the saved-frame interval 0.02')
    configs = []
    if mode == 'pilot':
        for i, (x, z, gap) in enumerate(itertools.product([0.10, 0.16, 0.22], [0.10, 0.16, 0.22], [0.02, 0.06, 0.10])):
            configs.append((f'pilot_{i:03d}', 'pilot', x, z, gap))
    else:
        # Independent stratified Latin-hypercube designs per split. No frame splitting.
        rng = random.Random(seed)
        for split, count in (split_counts or [('train', 96), ('validation', 16), ('test', 16)]):
            axes = []
            for lo, hi in [(0.10, 0.22), (0.10, 0.22), (0.02, 0.10)]:
                axis = [lo + (hi-lo) * (i+rng.random())/count for i in range(count)]
                rng.shuffle(axis)
                axes.append(axis)
            for i in range(count):
                configs.append((f'{split}_{i:03d}', split, *[a[i] for a in axes]))
    destination.mkdir(parents=True)
    rows = []
    for case, split, x, z, gap in configs:
        # Resolution variants belong to the same held-out release, never training.
        # A small campaign may reserve only a few test releases for resolution tests.
        resolution_test = split == 'test' and (resolution_test_count is None or
                          int(case.rsplit('_', 1)[1]) < resolution_test_count)
        resolutions = COUNTS if resolution_test else ['train']
        for res in resolutions:
            ident = f'{campaign}_{case}_{res}'
            cfg = scene((x,z), gap, res, duration, dt)
            # Relative to this generated config, portable if the repo is moved together.
            import os
            cfg['scene']['objects'][0]['asset'] = os.path.relpath(ROOT / 'assets/runtime/sphere/metadata.json', destination)
            path = destination / f'{ident}.json'
            raw = json.dumps(cfg, indent=2) + '\n'
            path.write_text(raw)
            rows.append({'id': ident, 'group': case, 'split': split, 'resolution': res,
                         'x': x, 'z': z, 'gap': gap, 'config': path.name,
                         'particle_count': cfg['sampling']['expected_particle_count'],
                         'sha256': hashlib.sha256(raw.encode()).hexdigest()})
    revision = subprocess.check_output(['git','rev-parse','HEAD'], cwd=ROOT, text=True).strip()
    manifest = {'schema_version': 1, 'teacher_revision': revision, 'seed': seed,
                'mode': mode, 'generator_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                'baseline_sha256': hashlib.sha256(BASE.read_bytes()).hexdigest(),
                'sphere_asset_preparation_id': json.loads((ROOT/'assets/runtime/sphere/metadata.json').read_text())['preparation_id'],
                'status': 'candidate_configs_not_physics_validated',
                'duration': duration, 'campaign': campaign, 'rows': rows}
    (destination / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return manifest


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=['pilot','production'])
    p.add_argument('--destination', type=Path, required=True)
    p.add_argument('--seed', type=int, default=20261212)
    p.add_argument('--duration', type=float, default=8.0, help='Default dataset horizon is 8 s; override for smoke runs')
    p.add_argument('--campaign', default='gaot8s_rm1', help='Unique run-ID prefix; change for different campaigns or smoke runs')
    a = p.parse_args()
    m = generate(a.destination.resolve(), a.mode, a.seed, a.duration, a.campaign)
    print(f"Wrote {len(m['rows'])} candidate configs. Physics acceptance is still required.")
