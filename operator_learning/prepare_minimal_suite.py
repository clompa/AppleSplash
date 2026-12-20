"""Prepare a small four-second campaign. Never launches simulations.

Twelve training releases are independently stratified over the whole release range;
they are not just the first twelve points from the larger campaign.
"""
import argparse
import json
import os
from pathlib import Path

from generate_dataset import ROOT, generate, scene
from prepare_training_suite import digest, install_water, teacher_hashes
from water_initialization import prepare, write_new

MINIMAL_SUITE = ROOT / 'operator_learning/experiments/sphere_drop_minimal_v2'
CAMPAIGN = 'gaot_min4s_v2'


def prepare_minimal(destination, train_water, dt=0.000625):
    saved = json.loads(train_water.read_text())
    if saved['dimension'] != 3 or len(saved['particles']) != 10976:
        raise ValueError('Expected the prepared 10,976-particle 3D water state')
    manifest = generate(destination, 'production', duration=4.0, campaign=CAMPAIGN,
                        split_counts=[('train', 12), ('validation', 3), ('test', 3)],
                        resolution_test_count=2, dt=dt)
    water_dir = destination / 'water_states'
    water_dir.mkdir()
    (water_dir / '.gitignore').write_text('*.json\n*.sha256\n')
    checksum = install_water(train_water, water_dir / 'train.json')
    manifest['water_states'] = {
        res: {'file': f'water_states/{res}.json',
              'sha256': checksum if res == 'train' else None}
        for res in ['train', 'coarse', 'fine']}
    manifest['water_preparation'] = []
    # Retain the existing water-preparation recipe at all resolutions. Only the
    # new drop integrations use the selected larger dt; loaded velocities survive.
    for res in ['train', 'coarse', 'fine']:
        path = destination / f'{CAMPAIGN}_water_{res}.json'
        prepare(path, res, 2.0)
        manifest['water_preparation'].append({
            'id': path.stem, 'config': path.name, 'resolution': res, 'sha256': digest(path)})
    for index, (x, z) in enumerate([(.16, .16), (.10, .10)]):
        path = destination / f'{CAMPAIGN}_calibration_{index:03d}_train.json'
        cfg = scene((x, z), .10, duration=4.0, dt=dt)
        cfg['scene']['objects'][0]['asset'] = os.path.relpath(
            ROOT / 'assets/runtime/sphere/metadata.json', destination)
        write_new(path, cfg)
        manifest['rows'].append({
            'id': path.stem, 'group': f'calibration_{index:03d}', 'split': 'calibration',
            'resolution': 'train', 'x': x, 'z': z, 'gap': .10,
            'config': path.name, 'particle_count': 10976})
    for row in manifest['rows']:
        path = destination / row['config']
        cfg = json.loads(path.read_text())
        cfg['scene']['water_state'] = manifest['water_states'][row['resolution']]['file']
        cfg['output']['save_water_state'] = False
        path.write_text(json.dumps(cfg, indent=2) + '\n')
        row['sha256'] = digest(path)
    manifest.update(
        status='short_impact_timestep_checks_only; full_calibration_still_required',
        split_counts={'train': 12, 'validation': 3, 'test': 3},
        resolution_test_groups=['test_000', 'test_001'],
        fixed_dt=dt, teacher_source_sha256=teacher_hashes(),
        suite_generator_sha256=digest(Path(__file__)),
        train_water_source={'source_time': saved['source_time'], 'sha256': checksum},
        minimum_free_gib=8,
        note='Small proof-of-concept dataset; three held-out releases give uncertain generalization estimates.')
    (destination / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--destination', type=Path, default=MINIMAL_SUITE)
    parser.add_argument('--train-water', type=Path,
                        default=ROOT / 'operator_learning/experiments/sphere_drop_v1/water_states/train.json')
    parser.add_argument('--dt', type=float, default=.000625)
    args = parser.parse_args()
    result = prepare_minimal(args.destination.resolve(), args.train_water.resolve(), args.dt)
    print(f"Prepared {len(result['rows'])} drops, including optional resolution/calibration cases. No runs launched.")
