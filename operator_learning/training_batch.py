"""Small staged queue around scripts/local_batch.sh. Default: one training drop.

All files are checked before launching a stage. Completed matching runs are audited
and skipped on restart; failed/partial runs are preserved and stop the queue.
"""
import argparse
import json
import math
import shlex
import shutil
import subprocess
from pathlib import Path

from activity_report import report
from audit_run import audit
from generate_dataset import ROOT
from prepare_training_suite import digest, install_water, teacher_hashes
from prepare_minimal_suite import MINIMAL_SUITE

STAGES = ['first', 'starter', 'calibration', 'train', 'validation', 'test', 'prepare', 'resolution', 'dataset']


def select(manifest, stage):
    if stage == 'prepare':
        return [r for r in manifest['water_preparation'] if r['resolution'] != 'train']
    rows = manifest['rows']
    if stage == 'dataset':
        return [r for r in rows if r['split'] in ['train', 'validation', 'test']
                and r['resolution'] == 'train']
    if stage in ['first', 'starter']:
        training = [r for r in rows if r['split'] == 'train']
        return training[:1 if stage == 'first' else 8]
    if stage == 'resolution':
        return [r for r in rows if r['split'] == 'test' and r['resolution'] != 'train']
    return [r for r in rows if r['split'] == stage and r['resolution'] == 'train']


def checked_water(suite, entry):
    path = suite / entry['file']
    if not path.is_file():
        raise ValueError(f'Missing {path}. Copy the pinned train input, or run --stage prepare for coarse/fine.')
    checksum = digest(path)
    pin = path.with_suffix('.sha256')
    if not pin.is_file() or pin.read_text().strip() != checksum:
        raise ValueError(f'Water checksum missing/mismatched: {path}')
    if entry['sha256'] is not None and entry['sha256'] != checksum:
        raise ValueError(f'Water differs from campaign manifest: {path}')
    saved = json.loads(path.read_text())
    if saved['schema_version'] != 1 or saved['dimension'] != 3:
        raise ValueError(f'Unsupported water state: {path}')
    # Full compatibility and new-object clearance are also checked by C++ at startup.
    for i, p in enumerate(saved['particles']):
        if p['id'] != i or any(len(p[k]) != 3 or not all(math.isfinite(v) for v in p[k])
                              for k in ['position', 'velocity']):
            raise ValueError(f'Invalid particle {i}: {path}')
    return saved, checksum


def preflight(suite, manifest, rows, preparation=False):
    current = teacher_hashes()
    changed = [p for p, h in manifest['teacher_source_sha256'].items() if current.get(p) != h]
    changed += [p for p in current if p not in manifest['teacher_source_sha256']]
    if changed:
        raise ValueError('Teacher changed since campaign preparation; review/create a new campaign: ' + ', '.join(changed))
    cache = {}
    for row in rows:
        path = suite / row['config']
        if digest(path) != row['sha256']:
            raise ValueError(f'Config hash mismatch: {path}')
        cfg = json.loads(path.read_text())
        for body in cfg['scene']['objects']:
            asset = (suite / body['asset']).resolve()
            if not asset.is_file():
                raise ValueError(f'Missing sphere asset: {asset}')
            if json.loads(asset.read_text())['preparation_id'] != manifest['sphere_asset_preparation_id']:
                raise ValueError(f'Sphere asset changed: {asset}')
        if preparation:
            continue
        res = row['resolution']
        if res not in cache:
            cache[res] = checked_water(suite, manifest['water_states'][res])
        saved, _ = cache[res]
        if cfg['scene']['water_state'] != manifest['water_states'][res]['file']:
            raise ValueError(f'Incorrect shared water input: {path}')
        if len(saved['particles']) != row['particle_count']:
            raise ValueError(f'Water particle count mismatch: {path}')
        settings = saved['settings']
        expected = {
            'tank_min': cfg['scene']['tank']['min'], 'tank_max': cfg['scene']['tank']['max'],
            'block_min': cfg['scene']['fluid_block']['min'], 'block_max': cfg['scene']['fluid_block']['max'],
            'spacing': cfg['sampling']['particle_spacing'], 'support_radius': cfg['kernel']['support_radius'],
            'rest_density': cfg['fluid']['rest_density'], 'gravity': cfg['fluid']['gravity'],
            'slice_depth': cfg['fluid'].get('slice_depth', 1.0),
            'xsph_epsilon': cfg['fluid']['xsph_epsilon'],
            'boundary_spacing': cfg['boundaries']['sample_spacing'],
            'boundary_offset_ratio': cfg['boundaries']['inward_offset_ratio']}
        if any(settings[k] != v for k, v in expected.items()):
            raise ValueError(f'Incompatible water settings: {path}')
    return cache


def validate_run(run, row, water_hash=None, preparation=False):
    """Read actual records, rather than trusting a previous audit marker."""
    status = json.loads((run / 'status.json').read_text())
    if status['state'] != 'completed':
        raise ValueError(f'Existing run is incomplete/failed; preserved for inspection: {run}')
    provenance = json.loads((run / 'provenance.json').read_text())
    if water_hash is not None and provenance.get('initial_water_state_sha256') != water_hash:
        raise ValueError(f'Existing run used different water: {run}')
    receipt = run / 'operator_learning/case.json'
    if receipt.is_file() and json.loads(receipt.read_text())['sha256'] != row['sha256']:
        raise ValueError(f'Existing run used a different case definition: {run}')
    records = run / 'records'
    if preparation:
        # The C++ exporter writes only complete, successful, non-deleting water runs.
        if not (records / 'water_state.json').is_file():
            raise ValueError(f'Water preparation did not export a state: {run}')
        return
    result = audit(records)
    (run / 'operator_learning/audit.json').write_text(json.dumps(result, indent=2) + '\n')
    if not result['accepted']:
        raise ValueError(f"Audit rejected {run}: {result['reasons']}")
    (run / 'operator_learning/activity.json').write_text(json.dumps(report(records), indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=STAGES, default='first')
    parser.add_argument('--suite', type=Path, default=MINIMAL_SUITE)
    parser.add_argument('--dry-run', action='store_true', help='Check inputs and print queue; launch nothing')
    parser.add_argument('--no-build', action='store_true', help='Use an already up-to-date executable')
    args = parser.parse_args()
    suite = args.suite.resolve()
    manifest = json.loads((suite / 'manifest.json').read_text())
    rows = select(manifest, args.stage)
    preparation = args.stage == 'prepare'
    water = preflight(suite, manifest, rows, preparation)
    print(f'Stage {args.stage}: {len(rows)} cases; existing completed cases will be audited and skipped.', flush=True)
    for row in rows:
        print(f"  {row['id']}", flush=True)
    if args.dry_run:
        print('Preflight passed. No builds or simulations launched.')
        return
    build = not args.no_build
    for row in rows:
        run = ROOT / 'outputs' / row['id']
        receipt = run / 'operator_learning'
        if not run.exists():
            reserve = manifest.get('minimum_free_gib', 0) * 1024**3
            # One main-resolution 4 s run costs about 0.5 GiB. Stop before each
            # new run rather than filling the disk during an unattended queue.
            if shutil.disk_usage(ROOT).free < reserve + 1024**3:
                raise ValueError(f'Insufficient free disk space: preserve {reserve / 1024**3:g} GiB plus 1 GiB for the next run')
            cmd = ['/usr/bin/bash', str(ROOT / 'scripts/local_batch.sh')]
            if not build:
                cmd.append('--no-build')
            cmd.append(str(suite / row['config']))
            print(shlex.join(cmd), flush=True)
            subprocess.run(cmd, cwd=ROOT, check=True)
            build = False
            # The managed launcher snapshots classical source. Add the small learning
            # manifest/tools too; never copy generated arrays or reports recursively.
            receipt.mkdir()
            shutil.copy2(suite / 'manifest.json', receipt / 'manifest.json')
            shutil.copy2(suite / row['config'], receipt / row['config'])
            for p in (ROOT / 'operator_learning').iterdir():
                if p.suffix in ['.py', '.sh', '.md']:
                    shutil.copy2(p, receipt / p.name)
            (receipt / 'case.json').write_text(json.dumps(row, indent=2) + '\n')
        elif not (receipt / 'case.json').is_file():
            raise ValueError(f'Existing run lacks a campaign receipt; refusing automatic reuse: {run}')
        checksum = None if preparation else water[row['resolution']][1]
        validate_run(run, row, checksum, preparation)
        if preparation:
            entry = manifest['water_states'][row['resolution']]
            install_water(run / 'records/water_state.json', suite / entry['file'])
            checked_water(suite, entry)
        print(f"Accepted: {row['id']} (visual/physical review still required)", flush=True)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        raise SystemExit(f'Batch stopped: {error}')
