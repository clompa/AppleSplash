"""Prepare/reconstruct one frame or a sequence of saved frames; no simulation changes or Blender work.

Run from repository root:
  uv run --locked --extra rendering python rendering/rendering_pipeline.py \
    outputs/render_baseline_01/records --time 0.4 --out outputs/render_baseline_01/rendering/frame_040
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np

if __package__:
    from .extrusion import extrude
    from .reconstruction import ReconstructionSettings, reconstruct
else:
    from extrusion import extrude
    from reconstruction import ReconstructionSettings, reconstruct


def read_frame(records, time, mode):
    if not math.isfinite(time):
        raise ValueError('Requested time must be finite')
    with (records / 'frames.csv').open() as stream:
        frames = list(csv.DictReader(stream))
    times = np.array([float(f['time']) for f in frames])
    if not len(times) or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError('Frame index must contain finite strictly increasing timestamps')
    if time < times[0] - 1e-9 or time > times[-1] + 1e-9:
        raise ValueError('Requested time is outside the recorded interval')
    index = int(np.argmin(abs(times - time)))
    path = (records / frames[index]['file']).resolve()
    if not path.is_relative_to(records.resolve()):
        raise ValueError('Frame path must remain inside the records directory')
    data = np.atleast_1d(np.genfromtxt(path, delimiter=',', names=True))
    axes = ['x', 'y'] if mode == 'extruded_2d' else ['x', 'y', 'z']
    if not set(['id'] + axes).issubset(data.dtype.names or ()):
        raise ValueError(f'Frame needs id and coordinate columns {axes}')
    if not np.array_equal(data['id'], np.arange(len(data))):
        raise ValueError('Expected stable consecutive IDs starting at zero')
    if mode == 'extruded_2d' and 'z' in data.dtype.names:
        raise ValueError('Frame already has z coordinates; use native_3d mode')
    return np.column_stack([data[a] for a in axes]), path, float(times[index])


def reconstruct_frame(records, time, out, preset, executable=None):
    """Reconstruct one nearest saved state and return its provenance/mesh statistics."""
    # Validate the preparation mode and protect the source records.
    mode = preset['mode']
    if mode not in ('extruded_2d', 'native_3d'):
        raise ValueError('Mode must be extruded_2d or native_3d')
    records = Path(records).resolve()
    out = Path(out).resolve()
    if out.is_relative_to(records):
        raise ValueError('Derived outputs must be outside simulation records')
    summary = json.loads((records/'summary.json').read_text())
    if summary['status'] != 'completed':
        raise ValueError('Select a completed run; inspect failed/running experiments separately')
    config = json.loads((records/'config.json').read_text())
    # Read the chosen saved state; extrusion is the only 2D-specific step.
    positions, path, actual_time = read_frame(records, time, mode)
    preparation = {'mode':mode, 'source_particle_count':len(positions)}
    if mode == 'extruded_2d':
        result = extrude(positions, **preset['extrusion'])
        positions = result.positions
        preparation.update({name:getattr(result, name) for name in
                            ('layer_count', 'layer_spacing_m', 'requested_depth_m', 'actual_depth_m')})
    elif 'extrusion' in preset:
        raise ValueError('Native 3D presets must omit extrusion settings')
    settings = ReconstructionSettings(**preset['reconstruction'])
    # Preserve the exact inputs/settings so this mesh can be regenerated.
    manifest = {'status':'running', 'records':str(records), 'source_frame':str(path),
                'source_sha256':{name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in
                                 [('frame',path), ('config',records/'config.json'), ('frame_index',records/'frames.csv'), ('summary',records/'summary.json')]},
                'requested_time_s':time, 'actual_time_s':actual_time,
                'time_selection':'nearest saved frame, no interpolation', 'preparation':preparation,
                'coordinates':'simulation XYZ [m]; Y up, Z depth; no Blender conversion',
                'tank':config['scene']['tank'], 'preset':preset,
                'rendering_source_sha256':{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                    for name in ('extrusion.py', 'reconstruction.py', 'rendering_pipeline.py')}}
    # Delegate geometry generation to the independent 3D reconstruction module.
    reconstruction = reconstruct(positions, settings, out, executable=executable)
    manifest.update(status='completed', reconstruction=reconstruction)
    if mode == 'extruded_2d':
        volume = len(positions) * config['sampling']['particle_spacing']**2 * preparation['layer_spacing_m']
        manifest['represented_extruded_volume_m3'] = volume
        manifest['mesh_volume_ratio'] = abs(reconstruction['mesh']['signed_volume_m3']) / volume
    (out/'manifest.json').write_text(json.dumps(manifest, indent=2)+'\n')
    return manifest



def select_sequence_frames(records, start=None, end=None, stride=1):
    """Select actual saved times, including the last sample in the requested range."""
    # Use timestamps from the index rather than inventing uniform simulation steps.
    with (Path(records)/'frames.csv').open() as stream:
        entries = list(csv.DictReader(stream))
    times = np.array([float(entry['time']) for entry in entries])
    if not len(times) or not np.isfinite(times).all() or np.any(np.diff(times) <= 0):
        raise ValueError('Frame index must contain finite strictly increasing timestamps')
    start = times[0] if start is None else start
    end = times[-1] if end is None else end
    if not math.isfinite(start) or not math.isfinite(end) or start > end or stride < 1:
        raise ValueError('Need a finite ordered interval and a positive stride')
    if start < times[0]-1e-9 or end > times[-1]+1e-9:
        raise ValueError('Requested interval extends beyond the recorded interval')
    candidates = times[(times >= start-1e-9) & (times <= end+1e-9)]
    if not len(candidates):
        raise ValueError('Interval contains no saved frames')
    selected = candidates[::stride].tolist()
    if selected[-1] != candidates[-1]:
        selected.append(float(candidates[-1]))
    return selected


def write_sequence(path, state):
    """Replace the index atomically so interruptions leave a readable progress record."""
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(state, indent=2)+'\n')
    temporary.replace(path)


def reconstruct_sequence(records, out, preset, *, start=None, end=None, stride=1, executable=None):
    """Write one mesh directory per saved time; never overwrite an existing sequence."""
    # Validate interval and destination before claiming a fresh output directory.
    records, out = Path(records).resolve(), Path(out).resolve()
    times = select_sequence_frames(records, start, end, stride)
    if out.is_relative_to(records):
        raise ValueError('Derived outputs must be outside simulation records')
    out.mkdir(parents=True, exist_ok=False)
    state = {'status':'running', 'records':str(records), 'preset':preset,
             'time_selection':'actual saved times; hold between samples, no interpolation',
             'requested_frame_count':len(times), 'stride':stride, 'frames':[]}
    index = out/'sequence.json'
    write_sequence(index, state)
    try:
        # Process sequentially and retain completed frames/logs if a later frame fails.
        for number, time in enumerate(times):
            directory = out/f'frame_{number:06d}'
            manifest = reconstruct_frame(records, time, directory, preset, executable)
            state['tank'] = manifest['tank']
            state['preparation'] = manifest['preparation']
            state['frames'].append({'time_s':manifest['actual_time_s'],
                                    'mesh':str(directory.relative_to(out)/'water.obj'),
                                    'particles':str(directory.relative_to(out)/'particles.vtk'),
                                    'statistics':manifest['reconstruction']['mesh']})
            write_sequence(index, state)
            print(f'Mesh {number+1}/{len(times)}: t={time:.6f} s', flush=True)
        state['status'] = 'completed'
    except Exception as error:
        state.update(status='failed', error=str(error))
        raise
    finally:
        write_sequence(index, state)
    return state


def main():
    """Keep CLI choices here; the conversion/reconstruction functions remain reusable."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('records', type=Path)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument('--time', type=float, help='Nearest saved time for one mesh')
    choice.add_argument('--sequence', action='store_true', help='Reconstruct a saved-frame sequence')
    parser.add_argument('--start', type=float, help='Sequence start in seconds, inclusive')
    parser.add_argument('--end', type=float, help='Sequence end in seconds, inclusive')
    parser.add_argument('--stride', type=int, default=1, help='Keep every Nth saved frame, plus endpoint')
    parser.add_argument('--out', type=Path, required=True, help='New output directory')
    parser.add_argument('--preset', type=Path, default=Path(__file__).parent/'presets/extruded_2d.json')
    parser.add_argument('--splashsurf', help='Optional CLI executable path')
    args = parser.parse_args()
    preset = json.loads(args.preset.read_text())
    if set(preset) - {'mode', 'extrusion', 'reconstruction'}:
        raise ValueError('Unknown preset keys')
    # Sequence controls do not silently change the existing single-frame behavior.
    if args.sequence:
        reconstruct_sequence(args.records, args.out, preset, start=args.start, end=args.end,
                             stride=args.stride, executable=args.splashsurf)
    else:
        if args.start is not None or args.end is not None or args.stride != 1:
            parser.error('--start, --end and --stride require --sequence')
        reconstruct_frame(args.records, args.time, args.out, preset, args.splashsurf)
    print(f'Reconstruction saved in {args.out}')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, RuntimeError, KeyError, TypeError) as error:
        print(f'Rendering pipeline failed: {error}', file=sys.stderr)
        raise SystemExit(1)
