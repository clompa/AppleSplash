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
from rigid_objects import world_meshes, sha256, local_file
from scene_layout import simulation_to_blender, native_tank_layout, render_threads
from blender_appearance import load_textured_object


def material(name, color, roughness):
    """A plain opaque surface keeps shape/alignment readable in the first render."""
    mat = bpy.data.materials.new(name)
    mat.use_nodes = True
    shader = mat.node_tree.nodes.get('Principled BSDF')
    shader.inputs['Base Color'].default_value = (*color, 1)
    shader.inputs['Roughness'].default_value = roughness
    return mat


def configured_material(name, settings):
    mat = material(name, settings['base_color'], settings['roughness'])
    shader = mat.node_tree.nodes['Principled BSDF']
    shader.inputs['Transmission Weight'].default_value = settings['transmission']
    shader.inputs['IOR'].default_value = settings['ior']
    return mat


def load_water_mesh(path, water_material):
    """Replace only water geometry, preserving the scene for future sequence renders."""
    vertices, faces = read_obj(path)
    # One proper rotation maps simulation (X,Y-up,Z-depth) to Blender Z-up.
    vertices = simulation_to_blender(vertices).tolist()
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


def load_rigid_meshes(root, objects, surface):
    """Use the exact physical mesh and recorded pose; same basis as the water."""
    keep = {'Visual object: '+item['id']:item['appearance']['profile_sha256']
            for item in objects if 'appearance' in item}
    for obj in list(bpy.data.objects):
        if obj.get('recorded_rigid_object', False):
            if obj.name in keep and obj.get('appearance_profile')==keep[obj.name]:
                continue
            mesh = obj.data
            bpy.data.objects.remove(obj, do_unlink=True)
            if mesh.users == 0:
                bpy.data.meshes.remove(mesh)
    for name, vertices, faces in world_meshes(root, objects):
        record = next(item for item in objects if item['id']==name)
        if 'appearance' in record:
            load_textured_object(root, record)
            continue
        mesh = bpy.data.meshes.new('Physical geometry: ' + name)
        mesh.from_pydata(simulation_to_blender(vertices).tolist(), [], faces.tolist())
        mesh.update()
        obj = bpy.data.objects.new('Physical object: ' + name, mesh)
        obj['recorded_rigid_object'] = True
        bpy.context.scene.collection.objects.link(obj)
        obj.data.materials.append(surface)
        for polygon in mesh.polygons:
            polygon.use_smooth = True


def wall(name, center, size, surface):
    """Create a rectangular wall whose thickness extends away from the fluid domain."""
    bpy.ops.mesh.primitive_cube_add(size=1, location=center)
    obj = bpy.context.object
    obj.name = name
    obj.dimensions = size
    bpy.ops.object.transform_apply(location=False, rotation=False, scale=True)
    obj.data.materials.append(surface)
    return obj


def create_scene(frame_directory, *, samples=32, opaque_water=False, style='cutaway', threads=None):
    """Construct a fixed tank/camera/light setup and load one recorded water state."""
    manifest = json.loads((frame_directory/'manifest.json').read_text())
    if manifest['status'] != 'completed':
        raise ValueError('Select a completed reconstructed frame')
    mode = manifest['preparation']['mode']
    if mode not in ('extruded_2d', 'native_3d'):
        raise ValueError('Unsupported reconstructed scene mode')
    native = mode == 'native_3d'
    lo, hi = manifest['tank']['min'], manifest['tank']['max']
    depth = hi[2]-lo[2] if native else manifest['preparation']['actual_depth_m']
    width, height = hi[0]-lo[0], hi[1]-lo[1]
    if min(width, height, depth) <= 0:
        raise ValueError('Tank dimensions and extrusion depth must be positive')

    # Start from an empty factory scene so user startup files cannot affect results.
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.unit_settings.system = 'METRIC'
    scene.unit_settings.scale_length = 1
    settings = json.loads((Path(__file__).parent/'materials/defaults.json').read_text())
    if opaque_water or not native:
        settings['water'].update(base_color=[.035,.32,.55], roughness=.3, transmission=0.)
    water_material = configured_material('Water material' if native else 'Opaque blue water', settings['water'])
    tank_material = configured_material('Neutral tank', settings['tank'])
    load_water_mesh(local_file(frame_directory, manifest.get('render_mesh', 'water.obj')), water_material)
    if native:
        solid_material = configured_material('Default solid', settings['solid'])
        load_rigid_meshes(frame_directory, manifest.get('objects', []), solid_material)
    scene['material_settings_json'] = json.dumps(settings)
    scene['appearance_settings_json'] = json.dumps({item['id']:item['appearance']
        for item in manifest.get('objects',[]) if 'appearance' in item})

    # The physical tank has a bottom and two side walls. Leave front/back open:
    # extrusion adds visible depth, but no front/back interaction was simulated.
    thickness = .02
    cx, cz = (lo[0]+hi[0])/2, (lo[1]+hi[1])/2
    if native:
        for spec in native_tank_layout(manifest['tank'],manifest.get('tank_boundary',{}).get('wall_thickness_m')):
            obj = wall(spec['name'], spec['center'], spec['size'], tank_material)
            obj.hide_render = spec['hidden']
            obj.hide_set(spec['hidden'])
        scene['cutaway_hidden_walls'] = 'Tank right, Tank front; display choice only'
    else:
        wall('Tank bottom', (cx,0,lo[1]-thickness/2),
             (width+2*thickness,depth,thickness), tank_material)
        wall('Tank left', (lo[0]-thickness/2,0,cz),
             (thickness,depth,height), tank_material)
        wall('Tank right', (hi[0]+thickness/2,0,cz),
             (thickness,depth,height), tank_material)

    # A fixed orthographic camera gives an easily compared technical view.
    target = Vector((cx,-(lo[2]+hi[2])/2,cz)) if native else Vector((cx,0,cz))
    scale = max(width,height,depth)
    bpy.ops.object.camera_add(location=target+scale*Vector((1.1,-1.5,1.1) if native else (.35,-1.5,.65)))
    camera = bpy.context.object
    camera.name = 'Fixed camera'
    camera.rotation_euler = (target-camera.location).to_track_quat('-Z','Y').to_euler()
    camera.data.type = 'ORTHO'
    camera.data.ortho_scale = (2.5 if native else 1.5)*scale
    scene.camera = camera

    # One broad light plus weak world illumination is sufficient for this baseline.
    bpy.ops.object.light_add(type='AREA', location=target+scale*Vector((-.5,-.8,1.5)))
    light = bpy.context.object
    light.name = 'Broad key light'
    light.data.energy = 400*scale**2 if native else 400
    light.data.shape = 'DISK'
    light.data.size = 2*scale
    light.rotation_euler = (target-light.location).to_track_quat('-Z','Y').to_euler()
    world = bpy.data.worlds.new('Plain background')
    world.use_nodes = True
    world.node_tree.nodes['Background'].inputs['Color'].default_value = (.65,.65,.65,1)
    world.node_tree.nodes['Background'].inputs['Strength'].default_value = .4
    scene.world = world

    # CPU Cycles provides a portable baseline; no motion blur for this still.
    scene.render.engine = 'CYCLES'
    scene.cycles.device = 'CPU'
    scene.cycles.samples = samples
    scene.cycles.use_denoising = True
    scene.cycles.seed = 0
    scene.cycles.transmission_bounces = 12
    scene.render.threads_mode = 'FIXED'
    scene.render.threads = render_threads(threads)
    scene.render.resolution_x, scene.render.resolution_y = 1280,720
    scene.render.resolution_percentage = 100
    scene.render.image_settings.file_format = 'PNG'
    scene.render.film_transparent = False
    scene['source_frame_directory'] = str(frame_directory)
    scene['simulation_time_s'] = manifest['actual_time_s']
    scene['visualization'] = ('Native 3D; recorded objects and water; cutaway tank' if native else
                              'Extruded 2D, opaque water; no front/back tank walls')
    if style=='dark_studio':
        if not native:
            raise ValueError('Dark glass studio currently requires a native 3D frame')
        from blender_studio import configure_studio
        configure_studio(scene,manifest,configured_material,wall)
    bpy.context.view_layer.update()
    if native:
        from bpy_extras.object_utils import world_to_camera_view
        corners = [world_to_camera_view(scene, camera, obj.matrix_world @ Vector(c))
                   for obj in scene.objects if obj.type == 'MESH' and not obj.hide_render
                   and (style=='cutaway' or obj.name!='Water')
                   for c in obj.bound_box]
        # Orthographic coordinates scale linearly about the image center. Include
        # the visible tank walls and margin, so the first still fits all geometry.
        factor = max(([1.] if style=='cutaway' else []) +
                     [2*abs(value-.5) for p in corners for value in (p.x,p.y)])
        camera.data.ortho_scale *= factor * 1.08
        if style=='dark_studio':
            scene['framing_reference']='tank and solid objects; escaped fluid may be outside frame'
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
    parser.add_argument('--threads',type=int,help='CPU threads; default Slurm allocation or four locally')
    parser.add_argument('--opaque-water', action='store_true', help='Opaque diagnostic water material')
    parser.add_argument('--style',choices=['cutaway','dark_studio'],default='cutaway')
    parser.add_argument('--resolution-percentage', type=int, default=100)
    args = parser.parse_args(sys.argv[sys.argv.index('--')+1:] if '--' in sys.argv else [])
    if args.samples < 1:
        parser.error('--samples must be positive')
    if not 1 <= args.resolution_percentage <= 100:
        parser.error('--resolution-percentage must be in [1,100]')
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
        scene = create_scene(frame, samples=args.samples, opaque_water=args.opaque_water,style=args.style,threads=args.threads)
        state['threads']=scene.render.threads
        scene.render.resolution_percentage = args.resolution_percentage
        resolved_materials = json.loads(scene['material_settings_json'])
        (out/'materials.json').write_text(json.dumps(resolved_materials, indent=2)+'\n')
        appearances = json.loads(scene['appearance_settings_json'])
        (out/'appearances.json').write_text(json.dumps(appearances,indent=2)+'\n')
        bpy.ops.file.pack_all()
        state['resolution_percentage'] = args.resolution_percentage
        state['style']=args.style
        if args.style=='dark_studio':
            (out/'studio.json').write_text(scene['studio_settings_json']+'\n')
            state['wall_thickness_m']=scene['wall_thickness_m']
            state['framing_reference']=scene['framing_reference']
            state['source_sha256']['studio_preset']=sha256(Path(__file__).parent/'presets/dark_studio.json')
            state['source_sha256']['studio_builder']=sha256(Path(__file__).with_name('blender_studio.py'))
        state['source_sha256']['material_defaults'] = sha256(Path(__file__).parent/'materials/defaults.json')
        state['source_sha256']['scene_layout'] = sha256(Path(__file__).with_name('scene_layout.py'))
        state['source_sha256']['rigid_objects'] = sha256(Path(__file__).with_name('rigid_objects.py'))
        for obj in json.loads((frame/'manifest.json').read_text()).get('objects', []):
            state['source_sha256'][obj['mesh']] = sha256(frame/obj['mesh'])
            for name in obj.get('appearance',{}).get('files',{}):
                state['source_sha256'][name] = sha256(frame/name)
        for name in ['blender_appearance.py','appearance.py']:
            state['source_sha256'][name] = sha256(Path(__file__).with_name(name))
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
