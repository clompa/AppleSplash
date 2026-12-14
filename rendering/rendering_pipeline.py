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
    from .rigid_objects import recorded_objects, export_objects
else:
    from extrusion import extrude
    from reconstruction import ReconstructionSettings, reconstruct
    from rigid_objects import recorded_objects, export_objects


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
    # Compaction preserves permanent IDs, so later frames can have gaps.
    # Require finite nonnegative integers in increasing order, not row numbers.
    ids = data['id']
    if (not np.isfinite(ids).all() or np.any(ids < 0) or
            np.any(ids != np.floor(ids)) or np.any(np.diff(ids) <= 0)):
        raise ValueError('Expected strictly increasing nonnegative integer particle IDs')
    if mode == 'extruded_2d' and 'z' in data.dtype.names:
        raise ValueError('Frame already has z coordinates; use native_3d mode')
    return np.column_stack([data[a] for a in axes]), path, float(times[index])


def experiment_preset(config):
    """Derive native-3D lengths; appearance choices remain documented defaults."""
    if type(config.get('dimension')) is not int or config['dimension'] != 3:
        raise ValueError('Automatic reconstruction requires dimension 3; '
                         '2D needs an explicit extrusion preset with a chosen depth')
    spacing = config['sampling']['particle_spacing']
    support = config['kernel']['support_radius']
    for name, value in [('particle_spacing', spacing), ('support_radius', support)]:
        if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
            raise ValueError(f'Experiment {name} must be finite and positive')
    return {'mode': 'native_3d', 'reconstruction': {
        'particle_radius_m': spacing / 2,
        'smoothing_length_m': support / 2,
        'cube_size_m': spacing / 4,
        'surface_threshold': .6,
        'mesh_smoothing_iters': 10}}


def reconstruct_frame(records, time, out, preset=None, executable=None):
    """Reconstruct one nearest saved state and return its provenance/mesh statistics."""
    # Validate the preparation mode and protect the source records.
    records = Path(records).resolve()
    config = json.loads((records/'config.json').read_text())
    automatic = preset is None
    preset = experiment_preset(config) if automatic else preset
    mode = preset['mode']
    if mode not in ('extruded_2d', 'native_3d'):
        raise ValueError('Mode must be extruded_2d or native_3d')
    out = Path(out).resolve()
    if out.is_relative_to(records):
        raise ValueError('Derived outputs must be outside simulation records')
    summary = json.loads((records/'summary.json').read_text())
    if summary['status'] != 'completed':
        raise ValueError('Select a completed run; inspect failed/running experiments separately')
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
    objects, object_hashes = (recorded_objects(records, path, actual_time, config)
                              if mode == 'native_3d' else ([], {}))
    # Preserve the exact inputs/settings so this mesh can be regenerated.
    manifest = {'status':'running', 'records':str(records), 'source_frame':str(path),
                'source_sha256':{name:hashlib.sha256(p.read_bytes()).hexdigest() for name,p in
                                 [('frame',path), ('config',records/'config.json'), ('frame_index',records/'frames.csv'), ('summary',records/'summary.json')]},
                'requested_time_s':time, 'actual_time_s':actual_time,
                'time_selection':'nearest saved frame, no interpolation', 'preparation':preparation,
                'coordinates':'simulation XYZ [m]; Y up, Z depth; no Blender conversion',
                'tank':config['scene']['tank'], 'preset':preset,
                'settings_source': 'experiment_config' if automatic else 'explicit_preset',
                'rendering_source_sha256':{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                    for name in ('extrusion.py', 'reconstruction.py', 'rendering_pipeline.py',
                                 'rigid_objects.py', 'appearance.py')}}
    manifest['source_sha256'].update(object_hashes)
    if mode == 'native_3d':
        metadata_path = records/'metadata.json'
        metadata = json.loads(metadata_path.read_text()) if metadata_path.exists() else {}
        contact = metadata.get('rigid_contact', {})
        thickness = contact.get('resolved_wall_thickness')
        origin = 'metadata.rigid_contact.resolved_wall_thickness'
        if thickness is None:
            thickness = config.get('rigid_contact', {}).get('wall_thickness', 0)
            origin = 'config.rigid_contact.wall_thickness'
            if thickness == 0:
                thickness = config['sampling']['particle_spacing']
                origin = 'default fluid particle spacing'
        if type(thickness) not in (int,float) or not math.isfinite(thickness) or thickness <= 0:
            raise ValueError('Recorded tank wall thickness must resolve to a positive finite length')
        manifest['tank_boundary'] = {'wall_thickness_m':thickness,'thickness_source':origin}
        if metadata_path.exists():
            manifest['source_sha256']['boundary_metadata'] = hashlib.sha256(metadata_path.read_bytes()).hexdigest()
    # Delegate geometry generation to the independent 3D reconstruction module.
    reconstruction = reconstruct(positions, settings, out, executable=executable)
    manifest.update(status='completed', reconstruction=reconstruction)
    manifest['objects'] = export_objects(objects, out)
    manifest['rigid_pose_convention'] = 'body COM local to simulation world; quaternion [w,x,y,z]'
    if mode == 'extruded_2d':
        volume = len(positions) * config['sampling']['particle_spacing']**2 * preparation['layer_spacing_m']
        manifest['represented_extruded_volume_m3'] = volume
        manifest['mesh_volume_ratio'] = abs(reconstruction['mesh']['signed_volume_m3']) / volume
    else:
        volume = len(positions) * config['sampling']['particle_spacing']**3
        manifest['represented_fluid_volume_m3'] = volume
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


def sequence_object(obj, prefix):
    result = obj | {'mesh':str(prefix/obj['mesh'])}
    if 'appearance' in obj:
        a = obj['appearance']
        result['appearance'] = a | {'visual_scene':str(prefix/a['visual_scene']),
                                    'files':{str(prefix/name):h for name,h in a['files'].items()}}
    return result


def reconstruct_sequence(records, out, preset=None, *, start=None, end=None, stride=1, executable=None):
    """Write one mesh directory per saved time; never overwrite an existing sequence."""
    # Validate interval and destination before claiming a fresh output directory.
    records, out = Path(records).resolve(), Path(out).resolve()
    times = select_sequence_frames(records, start, end, stride)
    resolved_preset = (experiment_preset(json.loads((records/'config.json').read_text()))
                       if preset is None else preset)
    if out.is_relative_to(records):
        raise ValueError('Derived outputs must be outside simulation records')
    out.mkdir(parents=True, exist_ok=False)
    state = {'status':'running', 'records':str(records), 'preset':resolved_preset,
             'settings_source': 'experiment_config' if preset is None else 'explicit_preset',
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
                                    'statistics':manifest['reconstruction']['mesh'],
                                    'mesh_volume_ratio':manifest.get('mesh_volume_ratio'),
                                    'objects': [sequence_object(obj, directory.relative_to(out))
                                                for obj in manifest.get('objects', [])]})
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
    parser.add_argument('--preset', type=Path,
                        help='Explicit override; otherwise derive native-3D settings from recorded config')
    parser.add_argument('--splashsurf', help='Optional CLI executable path')
    args = parser.parse_args()
    preset = json.loads(args.preset.read_text()) if args.preset else None
    if preset is not None and set(preset) - {'mode', 'extrusion', 'reconstruction'}:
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
