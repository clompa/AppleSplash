"""Build one minimal Blender scene from a reconstructed frame; optionally render it.

Run with Blender's Python, not the analysis virtual environment:
  blender --background --python-exit-code 1 --python rendering/blender_scene.py -- \
    FRAME_DIRECTORY --out NEW_DIRECTORY [--render]
Scene creation, mesh loading, and image rendering are separate functions so a
future animation driver can keep the scene and replace only the water mesh.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys

# Blender bundles bpy, mathutils and NumPy. Reuse our OBJ reader without requiring
# Splashsurf or the project's virtual environment inside Blender.
import bpy
from mathutils import Vector
sys.path.insert(0, str(Path(__file__).resolve().parent))
from reconstruction import read_obj


def material(name, color, roughness):
    """A plain opaque surface keeps shape/alignment readable in the first render."""
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    shader = mat.node_tree.nodes.get('Principled BSDF')
    shader.inputs['Base Color'].default_value = (*color, 1)
    shader.inputs['Roughness'].default_value = roughness
    return mat


def load_water_mesh(path, water_material):
    """Replace only water geometry, preserving the scene for future sequence renders."""
    vertices, faces = read_obj(path)
    # One proper rotation maps simulation (X,Y-up,Z-depth) to Blender Z-up.
    vertices = [(float(x), float(-z), float(y)) for x,y,z in vertices]
    previous = bpy.data.objects.get('Water')
    if previous:
        old_mesh = previous.data
        bpy.data.objects.remove(previous, do_unlink=True)
        if old_mesh.users == 0:
            bpy.data.meshes.remove(old_mesh)
    mesh = bpy.data.meshes.new('Water geometry')
    mesh.from_pydata(vertices, [], faces.tolist())
    mesh.update()
    water = bpy.data.objects.new('Water', mesh)
    bpy.context.scene.collection.objects.link(water)
    water.data.materials.append(water_material)
    # Smooth shading changes light interpolation, not reconstructed vertex positions.
    for polygon in mesh.polygons:
        polygon.use_smooth = True
    return water


def wall(name, center, size, surface):
    """Create a rectangular wall whose thickness extends away from the fluid domain."""
    bpy.ops.mesh.primitive_cube_add(size=1, location=center)
    obj = bpy.context.object
    obj.name = name
    obj.dimensions = size
    bpy.ops.object.transform_apply(location=False, rotation=False, scale=True)
    obj.data.materials.append(surface)
    return obj


def create_scene(frame_directory, *, samples=32):
    """Construct a fixed tank/camera/light setup and load one recorded water state."""
    manifest = json.loads((frame_directory/'manifest.json').read_text())
    if manifest['status'] != 'completed':
        raise ValueError('Select a completed reconstructed frame')
    if manifest['preparation']['mode'] != 'extruded_2d':
        raise ValueError('This first scene builder supports the current extruded 2D tank only')
    lo, hi = manifest['tank']['min'], manifest['tank']['max']
    depth = manifest['preparation']['actual_depth_m']
    width, height = hi[0]-lo[0], hi[1]-lo[1]
    if min(width, height, depth) <= 0:
        raise ValueError('Tank dimensions and extrusion depth must be positive')

    # Start from an empty factory scene so user startup files cannot affect results.
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.unit_settings.system = 'METRIC'
    scene.unit_settings.scale_length = 1
    water_material = material('Opaque blue water', (.035,.32,.55), .3)
    tank_material = material('Neutral tank', (.35,.38,.4), .65)
    load_water_mesh(frame_directory/'water.obj', water_material)

    # The physical tank has a bottom and two side walls. Leave front/back open:
    # extrusion adds visible depth, but no front/back interaction was simulated.
    thickness = .02
    cx, cz = (lo[0]+hi[0])/2, (lo[1]+hi[1])/2
    wall('Tank bottom', (cx,0,lo[1]-thickness/2),
         (width+2*thickness,depth,thickness), tank_material)
    wall('Tank left', (lo[0]-thickness/2,0,cz),
         (thickness,depth,height), tank_material)
    wall('Tank right', (hi[0]+thickness/2,0,cz),
         (thickness,depth,height), tank_material)

    # A fixed orthographic camera gives an easily compared technical view.
    target = Vector((cx,0,cz))
    scale = max(width,height,depth)
    bpy.ops.object.camera_add(location=target+scale*Vector((.35,-1.5,.65)))
    camera = bpy.context.object
    camera.name = 'Fixed camera'
    camera.rotation_euler = (target-camera.location).to_track_quat('-Z','Y').to_euler()
    camera.data.type = 'ORTHO'
    camera.data.ortho_scale = 1.5*scale
    scene.camera = camera

    # One broad light plus weak world illumination is sufficient for this baseline.
    bpy.ops.object.light_add(type='AREA', location=target+scale*Vector((-.5,-.8,1.5)))
    light = bpy.context.object
    light.name = 'Broad key light'
    light.data.energy = 400
    light.data.shape = 'DISK'
    light.data.size = 2*scale
    light.rotation_euler = (target-light.location).to_track_quat('-Z','Y').to_euler()
    world = bpy.data.worlds.new('Plain background')
    world.use_nodes = True
    world.node_tree.nodes['Background'].inputs['Color'].default_value = (.65,.65,.65,1)
    world.node_tree.nodes['Background'].inputs['Strength'].default_value = .4
    scene.world = world

    # CPU Cycles avoids machine-specific GPU configuration; modest settings keep
    # this first render bounded. No transmission, animation or motion blur yet.
    scene.render.engine = 'CYCLES'
    scene.cycles.device = 'CPU'
    scene.cycles.samples = samples
    scene.cycles.use_denoising = True
    scene.cycles.seed = 0
    scene.render.threads_mode = 'FIXED'
    scene.render.threads = 4
    scene.render.resolution_x, scene.render.resolution_y = 1280,720
    scene.render.resolution_percentage = 100
    scene.render.image_settings.file_format = 'PNG'
    scene.render.film_transparent = False
    scene['source_frame_directory'] = str(frame_directory)
    scene['simulation_time_s'] = manifest['actual_time_s']
    scene['visualization'] = 'Extruded 2D, opaque water; no front/back tank walls'
    return scene


def render_image(scene, image_path):
    """Render the existing scene without rebuilding geometry or changing the camera."""
    scene.render.filepath = str(image_path)
    bpy.ops.render.render(write_still=True)


def write_status(out, state):
    """Keep a small atomic status file that can be inspected while Blender runs."""
    state['updated_at'] = datetime.now(timezone.utc).isoformat()
    temp = out/'status.tmp'
    temp.write_text(json.dumps(state, indent=2)+'\n')
    temp.replace(out/'status.json')


def main():
    """Parse only arguments after Blender's '--'; protect existing output directories."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('frame_directory', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--render', action='store_true', help='Also render image.png after saving scene.blend')
    parser.add_argument('--samples', type=int, default=32)
    args = parser.parse_args(sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else [])
    if args.samples < 1:
        parser.error('--samples must be positive')
    frame, out = args.frame_directory.resolve(), args.out.resolve()
    if out.is_relative_to(frame):
        parser.error('Put derived output outside the reconstructed frame directory')
    out.mkdir(parents=True, exist_ok=False)

    # Record inputs, settings and progress separately from immutable simulation data.
    state = {'status':'creating_scene', 'source':str(frame), 'blender_version':bpy.app.version_string,
             'samples':args.samples,
             'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             'source_sha256':{
                 name:hashlib.sha256((frame/name).read_bytes()).hexdigest()
                 for name in ('manifest.json','water.obj')}}
    write_status(out,state)
    try:
        scene = create_scene(frame, samples=args.samples)
        scene.render.filepath = str(out/'image.png')
        bpy.ops.wm.save_as_mainfile(filepath=str(out/'scene.blend'))
        state.update(status='scene_ready', scene=str(out/'scene.blend'))
        write_status(out,state)
        if args.render:
            state['status'] = 'rendering'
            write_status(out,state)
            render_image(scene,out/'image.png')
            state.update(status='completed', image=str(out/'image.png'))
            write_status(out,state)
    except Exception as error:
        state.update(status='failed', error=str(error))
        write_status(out,state)
        raise


if __name__ == '__main__':
    main()
