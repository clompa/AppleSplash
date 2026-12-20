"""Render a cached mesh sequence through the existing minimal Blender scene.

  blender --background --python-exit-code 1 --python rendering/blender_animation.py -- \
    SEQUENCE --out NEW_DIRECTORY [--check]

--check builds/saves the scene and loads representative meshes, without rendering.
The normal path renders numbered PNGs, then encodes video.mp4 with system FFmpeg.
"""
import argparse
import bisect
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

# Keep timing helpers importable outside Blender for focused numerical tests.
if __package__:
    from .mesh_viewer import load_sequence, local_file
else:
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from mesh_viewer import load_sequence, local_file


def movie_schedule(times, fps):
    """Sample display intervals at FPS, holding states without an extra end frame."""
    if type(fps) is not int or fps <= 0:
        raise ValueError('FPS must be a positive integer')
    if not times or not all(math.isfinite(t) for t in times):
        raise ValueError('Need finite nonempty timestamps')
    if any(b <= a for a,b in zip(times,times[1:])):
        raise ValueError('Timestamps must be strictly increasing')
    # Allow tiny CSV roundoff at grid-aligned times, without extrapolating motion.
    count = max(1, math.ceil((times[-1]-times[0])*fps-1e-9))
    schedule = []
    for number in range(count):
        target = min(times[0]+number/fps,times[-1])
        index = max(0,bisect.bisect_right(times,target+1e-9)-1)
        schedule.append((target,index))
    return schedule


def render_dimensions(resolution, percentage):
    """Actual exported pixel dimensions; preserve the established 720p base."""
    bases = {'720p': (1280, 720), '1080p': (1920, 1080)}
    if resolution not in bases or type(percentage) is not int or not 1 <= percentage <= 100:
        raise ValueError('Need resolution 720p/1080p and integer percentage in [1,100]')
    return [value*percentage//100 for value in bases[resolution]]


def main():
    """Build once, change only water geometry, and retain progress after every image."""
    # Blender-only imports are intentionally isolated from movie_schedule().
    import bpy
    from mathutils import Vector
    from bpy_extras.object_utils import world_to_camera_view
    from blender_scene import create_scene, load_water_mesh, load_rigid_meshes, render_image, write_status

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sequence',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--fps',type=int,default=50)
    parser.add_argument('--samples',type=int,default=32)
    parser.add_argument('--threads',type=int)
    parser.add_argument('--ffmpeg',help='Explicit FFmpeg executable')
    parser.add_argument('--style',choices=['cutaway','dark_studio'],default='cutaway')
    parser.add_argument('--camera-view',choices=['studio','front'],default='studio')
    parser.add_argument('--resolution-percentage',type=int,default=100)
    parser.add_argument('--resolution', choices=['720p','1080p'], default='720p',
                        help='Base resolution before applying --resolution-percentage')
    parser.add_argument('--frame-start', type=int, default=0, help='First global movie frame, inclusive')
    parser.add_argument('--frame-end', type=int, help='Last global movie frame, exclusive')
    parser.add_argument('--images-only', action='store_true', help='Render PNGs for a later merge job')
    parser.add_argument('--check',action='store_true',help='Scene/mesh checks only; no images or video')
    args = parser.parse_args(sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else [])
    if args.samples < 1:
        parser.error('--samples must be positive')
    if not 1 <= args.resolution_percentage <= 100:
        parser.error('--resolution-percentage must be in [1,100]')
    root,out = args.sequence.resolve(),args.out.resolve()
    sequence,times = load_sequence(root)
    schedule = movie_schedule(times,args.fps)
    end = len(schedule) if args.frame_end is None else args.frame_end
    if not 0 <= args.frame_start < end <= len(schedule):
        parser.error('Require 0 <= frame-start < frame-end <= movie frame count')
    if (args.frame_start != 0 or end != len(schedule)) and not args.images_only:
        parser.error('Partial ranges require --images-only')
    if out.is_relative_to(root):
        parser.error('Put animation output outside the input sequence directory')
    ffmpeg = shutil.which(args.ffmpeg or 'ffmpeg')
    if not args.check and not args.images_only and not ffmpeg:
        parser.error('FFmpeg is required on PATH for video encoding')
    out.mkdir(parents=True,exist_ok=False)

    # Preserve the exact sequence, source code and movie-to-physics time mapping.
    state = {'status':'creating_scene','sequence':str(root), 'fps':args.fps,
             'samples':args.samples,'total_images':end-args.frame_start,'completed_images':0,
             'full_total_images':len(schedule), 'frame_start':args.frame_start,'frame_end':end,
             'recorded_duration_s':times[-1]-times[0], 'encoded_duration_s':len(schedule)/args.fps,
             'resolution_percentage':args.resolution_percentage,
             'resolution_preset':args.resolution,
             'resolution':render_dimensions(args.resolution,args.resolution_percentage),
             'style':args.style,
             'camera_view':args.camera_view,
             'view':'fixed tank-focused camera; escaped fluid/high splashes may be cropped',
             'visualization':'extruded 2D, opaque water, physical playback speed',
             'blender_version':bpy.app.version_string,
             'sequence_sha256':hashlib.sha256((root/'sequence.json').read_bytes()).hexdigest(),
             'script_sha256':{name:hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
                              for name in ('blender_animation.py','blender_scene.py','reconstruction.py','camera_views.py')}}
    write_status(out,state)
    mapping = [{'image':f'images/frame_{n:06d}.png','movie_time_s':n/args.fps,
                'simulation_target_s':target,'saved_time_s':times[index],
                'mesh':sequence['frames'][index]['mesh']}
               for n,(target,index) in enumerate(schedule)]
    (out/'frame_mapping.json').write_text(json.dumps(mapping[args.frame_start:end],indent=2)+'\n')
    try:
        # Reuse the approved scene setup once, retaining its camera, tank and lights.
        first = local_file(root,sequence['frames'][0]['mesh'])
        scene = create_scene(first.parent,samples=args.samples,style=args.style,threads=args.threads)
        state['threads']=scene.render.threads
        scene.render.resolution_x,scene.render.resolution_y = render_dimensions(args.resolution,100)
        scene.render.resolution_percentage = args.resolution_percentage
        from camera_views import apply_camera_view
        first_manifest=json.loads((first.parent/'manifest.json').read_text())
        state['camera']=apply_camera_view(scene,first_manifest,args.camera_view)
        state['visualization'] = scene['visualization']
        if args.camera_view=='front':
            scene['framing_reference']=state['camera']['description']
        state['materials'] = json.loads(scene['material_settings_json'])
        state['appearances'] = json.loads(scene['appearance_settings_json'])
        if args.style=='dark_studio':
            state['studio'] = json.loads(scene['studio_settings_json'])
            state['wall_thickness_m'] = scene['wall_thickness_m']
            state['view'] = scene['framing_reference']
            (out/'studio.json').write_text(json.dumps(state['studio'],indent=2)+'\n')
        (out/'appearances.json').write_text(json.dumps(state['appearances'],indent=2)+'\n')
        (out/'materials.json').write_text(json.dumps(state['materials'],indent=2)+'\n')
        scene.render.fps = args.fps
        scene.frame_start,scene.frame_end = 1,len(schedule)
        water_material = scene.objects['Water'].data.materials[0]
        solid_material = bpy.data.materials.get('Default solid')
        baseline_counts = (len(scene.objects), len(bpy.data.meshes))
        bpy.ops.file.pack_all()
        bpy.ops.wm.save_as_mainfile(filepath=str(out/'scene.blend'))

        # The check path loads start, 0.4 s, highest-splash and final meshes. Cropped
        # bounds are reported, not treated as errors for this tank-focused camera.
        if args.check:
            selected = sorted({0,min(range(len(times)),key=lambda i:abs(times[i]-.4)),
                               max(range(len(times)),key=lambda i:sequence['frames'][i]['statistics']['bounds_m']['max'][1]),
                               len(times)-1})
            checks = []
            for index in selected:
                water = load_water_mesh(local_file(root,sequence['frames'][index]['mesh']),water_material)
                if solid_material:
                    load_rigid_meshes(root, sequence['frames'][index].get('objects', []), solid_material)
                assert (len(scene.objects),len(bpy.data.meshes)) == baseline_counts
                assert len(water.data.polygons)==sequence['frames'][index]['statistics']['triangles']
                corners = [world_to_camera_view(scene,scene.camera,water.matrix_world @ Vector(c))
                           for c in water.bound_box]
                checks.append({'saved_time_s':times[index], 'triangles':len(water.data.polygons),
                               'bounds_inside_camera':all(0<p.x<1 and 0<p.y<1 and p.z>0 for p in corners)})
            state.update(status='checked',representative_frames=checks)
            write_status(out,state)
            print(json.dumps(checks,indent=2))
            return

        # Render the held recorded state at each movie time. Only the current mesh
        # remains resident; scene.frame_set() alone cannot animate external OBJ files.
        (out/'images').mkdir()
        current_index = 0
        for number in range(args.frame_start,end):
            _,index = schedule[number]
            if index != current_index:
                load_water_mesh(local_file(root,sequence['frames'][index]['mesh']),water_material)
                if solid_material:
                    load_rigid_meshes(root, sequence['frames'][index].get('objects', []), solid_material)
                current_index = index
            scene.frame_set(number+1)
            scene['simulation_time_s'] = times[index]
            state.update(status='rendering',current_image=number,current_saved_time_s=times[index])
            write_status(out,state)
            render_image(scene,out/mapping[number]['image'])
            state['completed_images'] = number-args.frame_start+1
            write_status(out,state)

        if args.images_only:
            state.update(status='rendered')
            write_status(out,state)
            return

        # Encode only after all images exist; an interrupted job keeps its PNGs.
        # Frames cover display intervals; there is no extra endpoint image.
        state['status'] = 'encoding'
        write_status(out,state)
        subprocess.run([ffmpeg,'-n','-framerate',str(args.fps),'-start_number','0',
                        '-i',str(out/'images/frame_%06d.png'),'-frames:v',str(len(schedule)),
                        '-c:v','libx264','-threads',str(scene.render.threads),
                        '-crf','18','-pix_fmt','yuv420p','-movflags','+faststart',
                        '-metadata','title=Recorded SPH water - tank-focused view',
                        str(out/'video.mp4')],check=True)
        state.update(status='completed',video=str(out/'video.mp4'))
        write_status(out,state)
    except Exception as error:
        state.update(status='failed',error=str(error))
        write_status(out,state)
        raise


if __name__ == '__main__':
    main()
