"""Audit an existing records/ directory; fail closed on missing/invalid data. No edits to runs."""
import argparse
import csv
import json
import math
from pathlib import Path


def audit(records, max_compression=0.01):
    reasons = []
    summary = json.loads((records / 'summary.json').read_text())
    config = json.loads((records / 'config.json').read_text())
    removal_enabled = config.get('particle_removal', {}).get('enabled', False)
    if removal_enabled and 'removed_particle_count' not in summary:
        reasons.append('enabled removal lacks count ledger')
    if summary.get('removed_particle_count', 0) != 0:
        reasons.append('particle deletion is excluded from fixed-material v1 data')
    ledger = records / 'particle_removals.jsonl'
    if removal_enabled and not ledger.is_file():
        reasons.append('missing particle removal event ledger')
    if ledger.is_file() and ledger.stat().st_size:
        reasons.append('nonempty particle removal event ledger')
    if summary.get('status') != 'completed':
        reasons.append('teacher did not complete successfully')
    for key in ['density_nonconverged_steps','divergence_nonconverged_steps','wall_penetration_steps','rigid_contact_failures']:
        if key not in summary or summary[key] != 0:
            reasons.append(f'{key} missing or nonzero')
    for key in ['peak_compression_max','fluid_object_peak_inside_count','fluid_object_max_penetration']:
        value = summary.get(key)
        if not isinstance(value, (int,float)) or not math.isfinite(value):
            reasons.append(f'{key} missing or nonfinite')
    if summary.get('peak_compression_max', float('inf')) > max_compression:
        reasons.append('compression exceeds provisional gate')
    if summary.get('fluid_object_peak_inside_count', -1) != 0:
        reasons.append('fluid centers inside object (or missing measurement)')
    with (records / 'frames.csv').open() as index_file:
        frames = list(csv.DictReader(index_file))
    duration = config['time']['duration']
    cadence = config['output']['frame_interval']
    if len(frames) != round(duration / cadence) + 1:
        reasons.append('unexpected frame count')
    expected_n = summary.get('particle_count')
    if expected_n != config['sampling'].get('expected_particle_count'):
        reasons.append('configured and recorded particle count disagree')
    for k, row in enumerate(frames):
        t = float(row['time'])
        if not math.isfinite(t) or abs(t - k*cadence) > 1e-8:
            reasons.append(f'frame {k}: nonuniform timestamp')
        path = records / row['file']
        count = 0
        with path.open() as f:
            reader = csv.DictReader(f)
            required = {'id','x','y','z','vx','vy','vz','density','density_error','divergence','support','fluid_neighbors','boundary_neighbors'}
            if not required.issubset(reader.fieldnames or []):
                reasons.append(f'frame {k}: missing particle columns')
            for i, particle in enumerate(reader):
                if int(particle['id']) != i or any(not math.isfinite(float(v)) for v in particle.values()):
                    reasons.append(f'frame {k}: invalid particle row {i}')
                    break
                count += 1
        if count != expected_n:
            reasons.append(f'frame {k}: particle count mismatch')
        body = json.loads(path.with_name(path.stem + '_bodies.json').read_text())
        if abs(float(body['time']) - t) > 1e-8:
            reasons.append(f'frame {k}: sphere timestamp mismatch')
        if len(body['bodies']) != 2:
            reasons.append(f'frame {k}: expected tank plus one sphere')
        else:
            b = body['bodies'][1]
            for key, size in [('position',3),('orientation',4),('linear_velocity',3),('angular_velocity',3)]:
                vals = b.get(key, [])
                if len(vals) != size or not all(math.isfinite(v) for v in vals):
                    reasons.append(f'frame {k}: invalid body {key}')
            q = b.get('orientation', [])
            if len(q) == 4 and abs(sum(v*v for v in q)-1) > 1e-6:
                reasons.append(f'frame {k}: nonunit quaternion')
    return {'accepted': not reasons, 'reasons': reasons, 'frames': len(frames),
            'gate': 'provisional_v1; rigid contact, energy and visual review still required'}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('records', type=Path)
    p.add_argument('--max-compression', type=float, default=0.01)
    a = p.parse_args()
    try:
        result = audit(a.records, a.max_compression)
    except (OSError,ValueError,KeyError,TypeError) as e:
        result = {'accepted':False,'reasons':[str(e)]}
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result['accepted'] else 1)
