"""Run with Blender --background --python-exit-code 1 --python THIS -- FRAME OUT.json."""
import json
from pathlib import Path
import sys
import tempfile
import numpy as np
import bpy
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'rendering'))
from blender_scene import create_scene
from reconstruction import read_obj
from rigid_objects import world_meshes
from scene_layout import simulation_to_blender

frame, out = [Path(p).resolve() for p in sys.argv[sys.argv.index('--')+1:]]
manifest = json.loads((frame/'manifest.json').read_text())
scene = create_scene(frame)
water = scene.objects['Water']
original, _ = read_obj(frame/'water.obj')
actual = np.array([v.co[:] for v in water.data.vertices])
np.testing.assert_allclose(actual, simulation_to_blender(original), rtol=1e-6, atol=1e-8)
for name, vertices, _ in world_meshes(frame, manifest['objects']):
    obj = scene.objects['Physical object: '+name]
    np.testing.assert_allclose(np.array([v.co[:] for v in obj.data.vertices]),
                               simulation_to_blender(vertices), rtol=1e-6, atol=1e-8)
walls = [obj for obj in scene.objects if obj.name.startswith('Tank ')]
assert len(walls)==5 and sum(obj.hide_render for obj in walls)==2
shader = water.data.materials[0].node_tree.nodes['Principled BSDF']
assert abs(shader.inputs['IOR'].default_value-1.333)<1e-5
assert shader.inputs['Transmission Weight'].default_value==1.
checks=[]
for obj in [water, scene.objects['Physical object: sphere']]:
    corners=[world_to_camera_view(scene,scene.camera,obj.matrix_world@Vector(c)) for c in obj.bound_box]
    assert all(0<p.x<1 and 0<p.y<1 and p.z>0 for p in corners),obj.name
    checks.append(obj.name)
scene = create_scene(frame, opaque_water=True)
assert scene.objects['Water'].data.materials[0].node_tree.nodes['Principled BSDF'].inputs['Transmission Weight'].default_value==0.
with tempfile.TemporaryDirectory() as tmp:
    legacy=Path(tmp)
    (legacy/'manifest.json').write_text(json.dumps({'status':'completed',
        'preparation':{'mode':'extruded_2d','actual_depth_m':.2},
        'tank':{'min':[0,0],'max':[.24,.24]},'actual_time_s':0.}))
    (legacy/'water.obj').write_bytes((frame/'water.obj').read_bytes())
    scene=create_scene(legacy)
    assert len(scene.objects)==6
    assert len(bpy.data.meshes)==4
out.write_text(json.dumps({'native_coordinates_match':True,'physical_pose_matches':True,
    'water_and_sphere_inside_camera':checks,'five_walls_two_hidden':True,
    'water_and_opaque_materials_checked':True,'legacy_2d_scene_checked':True,
    'blender_version':bpy.app.version_string},indent=2)+'\n')
print('Blender scene checks passed')
