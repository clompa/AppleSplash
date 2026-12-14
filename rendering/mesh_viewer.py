"""Inspect a reconstructed sequence in Polyscope, without rerunning physics.

Example: uv run --locked --extra rendering python rendering/mesh_viewer.py SEQUENCE
Use --check without a display, or --smoke --backend openGL3_egl to exercise replay.
"""
import argparse
import bisect
import json
from pathlib import Path
import sys
import time
import numpy as np

# Both direct script execution and module imports use the same OBJ reader.
if __package__:
    from .reconstruction import read_obj
    from .rigid_objects import world_meshes
else:
    from reconstruction import read_obj
    from rigid_objects import world_meshes


def local_file(root, name):
    """Resolve only files inside this sequence, making moved sequences portable."""
    path = (root/name).resolve()
    if not path.is_relative_to(root.resolve()) or not path.is_file():
        raise ValueError(f'Missing or out-of-sequence file: {name}')
    return path


def load_sequence(root):
    """Validate the sequence index before starting a graphics window."""
    state = json.loads((root/'sequence.json').read_text())
    if state['status'] != 'completed' or not state['frames']:
        raise ValueError('Select a completed, nonempty mesh sequence')
    times = [frame['time_s'] for frame in state['frames']]
    if not np.isfinite(times).all() or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError('Sequence times must be finite and strictly increasing')
    # Check paths up front; load geometry only as frames are displayed.
    for frame in state['frames']:
        local_file(root, frame['mesh'])
        local_file(root, frame['particles'])
        for obj in frame.get('objects', []):
            local_file(root, obj['mesh'])
    return state, times


def frame_at_time(times, target):
    """Hold the latest saved state; clamp to endpoints and never interpolate faces."""
    return max(0, min(len(times)-1, bisect.bisect_right(times, target)-1))


def read_particles(path):
    """Read our own ASCII VTK POINTS section for the optional particle overlay."""
    with path.open() as stream:
        for line in stream:
            if line.startswith('POINTS '):
                count = int(line.split()[1])
                xyz = np.loadtxt(stream, max_rows=count, ndmin=2)
                if xyz.shape != (count, 3) or not np.isfinite(xyz).all():
                    raise ValueError('Invalid particle coordinates in VTK')
                return xyz
    raise ValueError('VTK input has no POINTS section')


def tank_outline(state):
    """Draw physical wall outlines; depth connectors do not imply simulated end walls."""
    lo, hi = state['tank']['min'], state['tank']['max']
    depth = state['preparation'].get('actual_depth_m', .2)
    z0, z1 = (lo[2], hi[2]) if len(lo) == 3 else (-depth/2, depth/2)
    # Each depth plane has an open-top U; connectors indicate the extrusion extent.
    section = [(lo[0], hi[1]), (lo[0], lo[1]), (hi[0], lo[1]), (hi[0], hi[1])]
    points = np.array([[x,y,z] for z in (z0,z1) for x,y in section])
    edges = np.array([[0,1],[1,2],[2,3],[4,5],[5,6],[6,7],[0,4],[1,5],[2,6],[3,7]])
    if len(lo) == 3:
        edges = np.vstack((edges, [[0,3],[4,7]]))
    return points, edges


def main():
    """Keep UI and drawing here; index/time helpers can be tested without OpenGL."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sequence', type=Path)
    parser.add_argument('--check', action='store_true', help='Read/validate every mesh without graphics')
    parser.add_argument('--smoke', action='store_true', help='Display every frame once, then exit')
    parser.add_argument('--backend', default='auto', choices=['auto','openGL3_glfw','openGL3_egl','openGL_mock'])
    parser.add_argument('--screenshot', type=Path, help='Save one image and exit; use --frame to select it')
    parser.add_argument('--frame', type=int, default=0)
    parser.add_argument('--particles', action='store_true', help='Initially show prepared particles')
    parser.add_argument('--edges', action='store_true', help='Initially show triangle edges')
    parser.add_argument('--hide-objects', action='store_true', help='Initially hide physical rigid meshes')
    parser.add_argument('--water-opacity', type=float, default=1., help='Water opacity from 0 to 1')
    parser.add_argument('--fit', choices=['tank','all'], default='tank')
    args = parser.parse_args()
    if not 0 <= args.water_opacity <= 1:
        raise ValueError('--water-opacity must be between zero and one')
    root = args.sequence.resolve()
    state, times = load_sequence(root)
    if not 0 <= args.frame < len(times):
        raise ValueError('--frame is outside the sequence')
    if args.screenshot and args.screenshot.exists():
        raise ValueError('Screenshot path already exists')

    # This path exercises every saved mesh/particle input without graphics dependencies.
    if args.check:
        for frame in state['frames']:
            read_obj(local_file(root, frame['mesh']))
            read_particles(local_file(root, frame['particles']))
            world_meshes(root, frame.get('objects', []))
        print(f'Checked {len(times)} mesh/particle/rigid frames, t={times[0]:g} to {times[-1]:g} s')
        return

    # Import the optional GUI only after non-graphical validation has finished.
    import polyscope as ps
    import polyscope.imgui as ui
    ps.set_use_prefs_file(False)
    ps.init(backend=args.backend)
    ps.set_up_dir('y_up')
    ps.set_ground_plane_mode('none')
    ps.set_window_size(1280, 720)
    ps.set_automatically_compute_scene_extents(False)
    points, edges = tank_outline(state)
    ps.register_curve_network('physical tank outline', points, edges, radius=.0015, color=(.2,.2,.2))

    # Keep camera fitting explicit: mesh replacements must never move the viewpoint.
    all_lo, all_hi = points.min(axis=0), points.max(axis=0)
    for frame in state['frames']:
        # Include original particles too: a sparse droplet may vanish from the
        # reconstructed surface and must still be visible with Fit all + overlay.
        xyz = read_particles(local_file(root, frame['particles']))
        all_lo = np.minimum(all_lo, np.minimum(xyz.min(axis=0), frame['statistics']['bounds_m']['min']))
        all_hi = np.maximum(all_hi, np.maximum(xyz.max(axis=0), frame['statistics']['bounds_m']['max']))
        for _, vertices, _ in world_meshes(root, frame.get('objects', [])):
            all_lo = np.minimum(all_lo, vertices.min(axis=0))
            all_hi = np.maximum(all_hi, vertices.max(axis=0))
    def fit_camera(which):
        low, high = (all_lo, all_hi) if which == 'all' else (points.min(axis=0), points.max(axis=0))
        center = (low+high)/2
        scale = max(float(np.max(high-low)), .01)
        ps.set_bounding_box(low, high)
        direction = [1.53, 1.36, 2.21] if state['preparation']['mode'] == 'native_3d' else [.35,.25,1.3]
        ps.look_at(center + scale*np.array(direction), center)

    # Mutable playback state lives in one small dictionary shared with the callback.
    playback = {'index':args.frame, 'playing':False, 'time':times[args.frame],
                'speed':1., 'particles':args.particles, 'edges':args.edges,
                'objects':not args.hide_objects, 'opacity':args.water_opacity,
                'object_names':set(), 'last_tick':time.monotonic()}
    def display_frame(index):
        frame = state['frames'][index]
        vertices, faces = read_obj(local_file(root, frame['mesh']))
        # Topology changes: replace the named structure, not just vertex positions.
        mesh = ps.register_surface_mesh('water', vertices, faces, color=(.12,.5,.8), smooth_shade=True)
        mesh.set_edge_width(1. if playback['edges'] else 0.)
        mesh.set_transparency(playback['opacity'])
        names = set()
        if playback['objects']:
            for name, vertices, faces in world_meshes(root, frame.get('objects', [])):
                label = 'physical object: ' + name
                names.add(label)
                rigid = ps.register_surface_mesh(label, vertices, faces, color=(.8,.18,.08),
                                                 smooth_shade=True)
                rigid.set_edge_width(1. if playback['edges'] else 0.)
        for name in playback['object_names'] - names:
            ps.remove_surface_mesh(name)
        playback['object_names'] = names
        if playback['particles']:
            xyz = read_particles(local_file(root, frame['particles']))
            ps.register_point_cloud('prepared particles', xyz, radius=.002, color=(1.,.5,.05))
        elif ps.has_point_cloud('prepared particles'):
            ps.remove_point_cloud('prepared particles')
        playback['index'] = index

    def select_frame(index):
        # Manual stepping/scrubbing pauses time and lands exactly on a saved sample.
        playback.update(playing=False, time=times[index])
        display_frame(index)

    def callback():
        # Advance by elapsed wall time, not number of UI refreshes. Slow drawing may
        # skip samples; frame stepping remains available to inspect every mesh.
        now = time.monotonic()
        elapsed = now-playback['last_tick']
        playback['last_tick'] = now
        if playback['playing']:
            playback['time'] = min(times[-1], playback['time']+elapsed*playback['speed'])
            index = frame_at_time(times, playback['time'])
            if index != playback['index']:
                display_frame(index)
            if playback['time'] >= times[-1]:
                playback['playing'] = False

        # Controls expose physical time, saved-frame selection, and simple debug overlays.
        ui.TextUnformatted("Extruded 2D" if state['preparation']['mode']=='extruded_2d' else 'Native 3D')
        ui.TextUnformatted(f"Frame {playback['index']+1}/{len(times)} | saved t={times[playback['index']]:.6f} s")
        ratio = state['frames'][playback['index']].get('mesh_volume_ratio')
        if ratio is not None:
            ui.TextUnformatted(f'Reconstructed / particle volume: {ratio:.4f} (visual diagnostic)')
        if ui.Button('Pause' if playback['playing'] else 'Play'):
            if playback['index'] == len(times)-1:
                select_frame(0)
            playback['playing'] = not playback['playing']
        ui.SameLine()
        if ui.Button('Previous'):
            select_frame(max(0,playback['index']-1))
        ui.SameLine()
        if ui.Button('Next'):
            select_frame(min(len(times)-1,playback['index']+1))
        changed, index = ui.SliderInt('Frame', playback['index'], 0, len(times)-1)
        if changed:
            select_frame(index)
        _, playback['speed'] = ui.SliderFloat('Speed',playback['speed'],.1,2.)
        for label, key in [('Prepared particles','particles'), ('Mesh edges','edges'),
                           ('Physical objects','objects')]:
            changed, playback[key] = ui.Checkbox(label,playback[key])
            if changed:
                display_frame(playback['index'])
        changed, playback['opacity'] = ui.SliderFloat('Water opacity',playback['opacity'],0.,1.)
        if changed:
            ps.get_surface_mesh('water').set_transparency(playback['opacity'])
        if ui.Button('Fit tank'):
            fit_camera('tank')
        ui.SameLine()
        if ui.Button('Fit all particles/meshes'):
            fit_camera('all')
        ui.TextUnformatted('Tank camera can hide escaped fluid; Fit all shows its full extent.')

    # Initialize once, then either inspect interactively or exercise every topology change.
    display_frame(args.frame)
    fit_camera(args.fit)
    ps.set_user_callback(callback)
    if args.smoke:
        for index in range(len(times)):
            select_frame(index)
            ps.frame_tick()
        print(f'Displayed all {len(times)} meshes successfully')
    elif args.screenshot:
        args.screenshot.parent.mkdir(parents=True, exist_ok=True)
        ps.frame_tick()
        ps.screenshot(str(args.screenshot), transparent_bg=False, include_UI=True)
        print(args.screenshot)
    else:
        ps.show()


if __name__ == '__main__':
    # A concise terminal error is more useful here than a traceback for invalid inputs.
    try:
        main()
    except (ValueError, OSError, RuntimeError, KeyError, TypeError) as error:
        print(f'Mesh viewer failed: {error}', file=sys.stderr)
        raise SystemExit(1)
