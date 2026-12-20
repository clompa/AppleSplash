"""Export completed managed runs to small, memory-mappable NumPy arrays.

The recorder's CSV/JSON files remain the ground truth. This script never reads an
active run, modifies a run, renumbers particles, or mixes teacher configurations.
"""
import argparse
import csv
import json
import shutil
import tempfile
from pathlib import Path

import numpy as np

from audit_run import audit
from generate_dataset import ROOT
from prepare_minimal_suite import MINIMAL_SUITE
from prepare_training_suite import digest
from physics import capture_physics

DEFAULT_DATASET = ROOT / 'operator_learning/datasets/minimal_v2'
SCHEMA = 1


def read_frame(path):
    """Keep IDs as integers; only positions and final velocities become targets."""
    table = np.loadtxt(path, delimiter=',', skiprows=1, ndmin=2)
    with path.open() as f:
        columns = next(csv.reader(f))
    if not np.isfinite(table).all():
        raise ValueError(f'Non-finite frame: {path}')
    ids = table[:, columns.index('id')]
    if not np.array_equal(ids, np.arange(len(table))):
        raise ValueError(f'Missing, reordered or non-integer IDs: {path}')
    positions = table[:, [columns.index(k) for k in ['x', 'y', 'z']]]
    velocities = table[:, [columns.index(k) for k in ['vx', 'vy', 'vz']]]
    return positions, velocities


def read_body(path, expected_time):
    sidecar = json.loads(path.read_text())
    if abs(sidecar['time'] - expected_time) > 1e-8:
        raise ValueError(f'Body/frame timestamps disagree: {path}')
    bodies = [b for b in sidecar['bodies'] if b['id'] == 'sphere']
    if len(bodies) != 1:
        raise ValueError(f'Expected exactly one sphere: {path}')
    body = bodies[0]
    values = np.array(body['position'] + body['linear_velocity'] +
                      body['orientation'] + body['angular_velocity'], dtype=np.float64)
    if values.shape != (13,) or not np.isfinite(values).all():
        raise ValueError(f'Invalid sphere state: {path}')
    if abs(np.linalg.norm(values[6:10]) - 1) > 1e-6:
        raise ValueError(f'Non-unit quaternion: {path}')
    return values


def export_one(suite, manifest, row, output_root, dataset):
    run = output_root / row['id']
    if json.loads((run / 'status.json').read_text())['state'] != 'completed':
        raise ValueError(f'Only completed managed runs can be exported: {run}')
    cfg_path = suite / row['config']
    if digest(cfg_path) != row['sha256']:
        raise ValueError(f'Campaign config changed: {cfg_path}')
    cfg = json.loads(cfg_path.read_text())
    recorded_cfg = json.loads((run / 'records/config.json').read_text())
    # Frozen paths/default fields may differ, but the actual teacher numerics and
    # tank must agree with the campaign. A receipt alone cannot prove that.
    for section in ['fluid', 'sampling', 'kernel', 'boundaries', 'solver', 'time', 'particle_removal']:
        for key, value in cfg[section].items():
            if recorded_cfg[section].get(key) != value:
                raise ValueError(f'Recorded teacher setting differs: {section}.{key}')
    for key in ['tank', 'fluid_block']:
        if recorded_cfg['scene'][key] != cfg['scene'][key]:
            raise ValueError(f'Recorded scene differs: {key}')
    expected_body = cfg['scene']['objects'][0]
    recorded_body = recorded_cfg['scene']['objects'][0]
    for key, value in expected_body.items():
        if key != 'asset' and recorded_body.get(key) != value:
            raise ValueError(f'Recorded sphere setting differs: {key}')
    provenance = json.loads((run / 'provenance.json').read_text())
    receipt = json.loads((run / 'operator_learning/case.json').read_text())
    if receipt['sha256'] != row['sha256']:
        raise ValueError(f'Run does not match its campaign row: {run}')
    for path, checksum in manifest['teacher_source_sha256'].items():
        if provenance['source_sha256'].get(path) != checksum:
            raise ValueError(f'Teacher source mismatch: {run}, {path}')
    water_path = suite / manifest['water_states'][row['resolution']]['file']
    water_hash = digest(water_path)
    pinned = manifest['water_states'][row['resolution']]['sha256']
    if pinned is not None and pinned != water_hash:
        raise ValueError('Prepared water differs from the campaign')
    if provenance['initial_water_state_sha256'] != water_hash:
        raise ValueError(f'Run used a different prepared water state: {run}')
    dataset.mkdir(parents=True, exist_ok=True)
    dataset_manifest = dataset / 'manifest.json'
    if dataset_manifest.exists():
        if json.loads(dataset_manifest.read_text()) != manifest:
            raise ValueError('This export directory belongs to a different campaign manifest')
    else:
        with dataset_manifest.open('x') as output:
            output.write(json.dumps(manifest, indent=2) + '\n')
    capture_physics(run / 'records', recorded_cfg, manifest, dataset)
    # Refuse to reuse an unrelated export; check stored bytes as well as metadata.
    destination = dataset / row['id']
    if destination.exists():
        metadata = json.loads((destination / 'metadata.json').read_text())
        if (metadata['schema_version'] != SCHEMA or metadata['case'] != row or
                metadata['water_sha256'] != water_hash):
            raise ValueError(f'Different export already exists: {destination}')
        for name, checksum in metadata['array_sha256'].items():
            if digest(destination / name) != checksum:
                raise ValueError(f'Existing export is corrupted: {destination / name}')
        print(f'Already exported: {row["id"]}', flush=True)
        return destination

    records = run / 'records'
    result = audit(records)
    if not result['accepted']:
        raise ValueError(f'Cannot export rejected teacher {run}: {result["reasons"]}')
    with (records / 'frames.csv').open() as f:
        frames = list(csv.DictReader(f))
    times = np.array([float(frame['time']) for frame in frames], dtype=np.float64)
    count = row['particle_count']
    q, _ = read_frame(records / frames[0]['file'])
    prepared = json.loads(water_path.read_text())['particles']
    prepared_q = np.array([p['position'] for p in prepared])
    prepared_v = np.array([p['velocity'] for p in prepared])
    if q.shape != (count, 3) or not np.allclose(q, prepared_q, rtol=0, atol=1e-12):
        raise ValueError('Initial coordinates do not match the pinned physical water')

    temporary = Path(tempfile.mkdtemp(prefix=f'.{row["id"]}-', dir=dataset))
    try:
        water = np.lib.format.open_memmap(temporary / 'water.npy', mode='w+',
                                        dtype='float32', shape=(len(times), count, 6))
        sphere = np.empty((len(times), 13), dtype=np.float32)
        original_quaternions = np.empty((len(times), 4), dtype=np.float64)
        max_roundtrip_error = 0.0
        for index, frame in enumerate(frames):
            path = records / frame['file']
            x, velocity = read_frame(path)
            if x.shape != (count, 3):
                raise ValueError(f'Particle count changed: {path}')
            if index == 0 and not np.allclose(velocity, prepared_v, rtol=0, atol=1e-12):
                raise ValueError('Prepared velocities were not preserved')
            water[index, :, :3] = x - q
            water[index, :, 3:] = velocity
            body = read_body(path.with_name(path.stem + '_bodies.json'), times[index])
            original_quaternions[index] = body[6:10]
            if index and np.dot(body[6:10], sphere[index - 1, 6:10]) < 0:
                body[6:10] *= -1  # Q and -Q describe the same orientation.
            sphere[index] = body
            # Check every frame, not just a convenient subset. q is stored as FP64
            # so roundoff comes only from compact target fields.
            error = max(np.max(np.abs(q + water[index, :, :3] - x)),
                        np.max(np.abs(water[index, :, 3:] - velocity)),
                        np.max(np.abs(sphere[index] - body)))
            max_roundtrip_error = max(max_roundtrip_error, float(error))
        if max_roundtrip_error > 1e-6:
            raise ValueError(f'FP32 export round-trip error: {max_roundtrip_error}')
        water.flush()
        del water
        np.save(temporary / 'reference.npy', q)
        np.save(temporary / 'sphere.npy', sphere)
        np.save(temporary / 'quaternion_original.npy', original_quaternions)
        np.save(temporary / 'time.npy', times)
        metadata = {
            'schema_version': SCHEMA, 'campaign': manifest['campaign'], 'case': row,
            'source_run': str(run.resolve()), 'water_sha256': water_hash,
            'teacher_source_sha256': manifest['teacher_source_sha256'],
            'fixed_dt': cfg['time']['initial_dt'], 'duration': cfg['time']['duration'],
            'frame_interval': cfg['output']['frame_interval'],
            'initial_sphere_center': cfg['scene']['objects'][0]['position'],
            'spacing': cfg['sampling']['particle_spacing'],
            'units': 'metres, seconds, metres/second, radians/second; quaternion wxyz',
            'water_channels': ['dx', 'dy', 'dz', 'vx', 'vy', 'vz'],
            'sphere_channels': ['x', 'y', 'z', 'vx', 'vy', 'vz', 'qw', 'qx', 'qy', 'qz', 'wx', 'wy', 'wz'],
            'audit': result, 'max_roundtrip_error': max_roundtrip_error,
            'array_sha256': {p.name: digest(p) for p in temporary.glob('*.npy')}}
        (temporary / 'metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
        temporary.rename(destination)
    except BaseException:
        shutil.rmtree(temporary)
        raise
    print(f'Exported {row["id"]}: {len(times)} frames; round-trip error {max_roundtrip_error:.3g}', flush=True)
    return destination


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite', type=Path, default=MINIMAL_SUITE)
    parser.add_argument('--output-root', type=Path, default=ROOT / 'outputs')
    parser.add_argument('--destination', type=Path, default=DEFAULT_DATASET)
    parser.add_argument('--split', choices=['calibration', 'train', 'validation', 'test', 'all'], default='train')
    parser.add_argument('--completed-only', action='store_true', help='Explicitly skip missing/active/failed runs')
    args = parser.parse_args()
    suite = args.suite.resolve()
    manifest = json.loads((suite / 'manifest.json').read_text())
    for row in manifest['rows']:
        if row['resolution'] != 'train' or (args.split != 'all' and row['split'] != args.split):
            continue
        status = args.output_root / row['id'] / 'status.json'
        if args.completed_only and (not status.exists() or json.loads(status.read_text())['state'] != 'completed'):
            print(f'Skipping incomplete run: {row["id"]}', flush=True)
            continue
        export_one(suite, manifest, row, args.output_root.resolve(), args.destination.resolve())


if __name__ == '__main__':
    main()
