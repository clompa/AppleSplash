"""Write the v1 training campaign, pinning one prepared water input per resolution.

Only writes configs and copies an existing water state. Never runs the simulator.
The smaller generic generator remains the single source of scene/split settings.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

from generate_dataset import ROOT, generate, scene
from water_initialization import prepare, write_new

DEFAULT_SUITE = ROOT / 'operator_learning/experiments/sphere_drop_v1'


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def teacher_hashes():
    """Detect physics/launcher edits between batches, including uncommitted edits."""
    paths = list((ROOT / 'src').glob('*.cpp')) + list((ROOT / 'src').glob('*.h'))
    paths += [ROOT / name for name in ['CMakeLists.txt', 'apps/run.cpp',
              'scripts/build.sh', 'scripts/local_batch.sh', 'scripts/experiment.py',
              'scripts/provenance.py']]
    paths += [p for p in (ROOT / 'cmake').rglob('*') if p.is_file()]
    return {str(p.relative_to(ROOT)): digest(p) for p in sorted(paths)}


def install_water(source, destination):
    """Copy bytes without changing physical state. Refuse a different existing input."""
    raw = source.read_bytes()
    checksum = hashlib.sha256(raw).hexdigest()
    if destination.exists():
        if digest(destination) != checksum:
            raise ValueError(f'Refusing different water state: {destination}')
    else:
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open('xb') as output:
            output.write(raw)
    destination.with_suffix('.sha256').write_text(checksum + '\n')
    return checksum


def prepare_suite(destination, train_water):
    # Check input before creating a campaign directory; regeneration needs a new name.
    saved = json.loads(train_water.read_text())
    if saved['dimension'] != 3 or len(saved['particles']) != 10976:
        raise ValueError('Expected the prepared 10,976-particle 3D water state')
    manifest = generate(destination, 'production', campaign='gaot_train_v1')
    water_dir = destination / 'water_states'
    water_dir.mkdir()
    (water_dir / '.gitignore').write_text('*.json\n*.sha256\n')
    checksum = install_water(train_water, water_dir / 'train.json')
    manifest['water_states'] = {
        res: {'file': f'water_states/{res}.json',
              'sha256': checksum if res == 'train' else None}
        for res in ['train', 'coarse', 'fine']}
    manifest['water_preparation'] = []
    for res in ['train', 'coarse', 'fine']:
        path = destination / f'gaot_water_v1_{res}.json'
        prepare(path, res, 2.0)
        manifest['water_preparation'].append({
            'id': path.stem, 'config': path.name, 'resolution': res,
            'sha256': digest(path)})

    # Calibration covers the envelope separately from the random held-out releases.
    for index, (x, z, gap) in enumerate([
        (.16, .16, .02), (.16, .16, .10), (.10, .10, .02),
        (.10, .10, .10), (.22, .22, .02), (.22, .22, .10)]):
        ident = f'gaot_train_v1_calibration_{index:03d}_train'
        path = destination / f'{ident}.json'
        cfg = scene((x, z), gap)
        cfg['scene']['objects'][0]['asset'] = os.path.relpath(
            ROOT / 'assets/runtime/sphere/metadata.json', destination)
        write_new(path, cfg)
        manifest['rows'].append({
            'id': ident, 'group': f'calibration_{index:03d}', 'split': 'calibration',
            'resolution': 'train', 'x': x, 'z': z, 'gap': gap,
            'config': path.name, 'particle_count': 10976})

    for row in manifest['rows']:
        path = destination / row['config']
        cfg = json.loads(path.read_text())
        cfg['scene']['water_state'] = manifest['water_states'][row['resolution']]['file']
        cfg['output']['save_water_state'] = False
        path.write_text(json.dumps(cfg, indent=2) + '\n')
        row['sha256'] = digest(path)
    manifest['status'] = 'prepared_inputs; each_drop_requires_audit_and_visual_review'
    manifest['teacher_source_sha256'] = teacher_hashes()
    manifest['suite_generator_sha256'] = digest(Path(__file__))
    manifest['train_water_source'] = {
        'path_at_preparation': os.path.relpath(train_water, ROOT),
        'source_time': saved['source_time'], 'sha256': checksum,
        'note': 'Prepared water retains residual velocity; not an equilibrium certificate.'}
    (destination / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return manifest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--destination', type=Path, default=DEFAULT_SUITE)
    parser.add_argument('--train-water', type=Path,
                        default=ROOT / 'outputs/prepare_water_train/records/water_state.json')
    args = parser.parse_args()
    result = prepare_suite(args.destination.resolve(), args.train_water.resolve())
    print(f"Prepared {len(result['rows'])} drops and 3 water-only configs. No runs launched.")
