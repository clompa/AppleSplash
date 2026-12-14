"""Run with Blender opening a studio scene, then --python THIS -- OUT.json."""
import json
from pathlib import Path
import sys
import bpy
import numpy as np
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector

scene=bpy.context.scene
glass=scene.objects['Glass sides'];base=scene.objects['Solid tank base']
assert not glass.hide_render and not base.hide_render
assert len(glass.data.vertices)==16 and len(glass.data.polygons)==32
assert not any(obj.name.startswith('Tank ') for obj in scene.objects)
shader=glass.data.materials[0].node_tree.nodes['Principled BSDF']
assert shader.inputs['Transmission Weight'].default_value==1.
assert abs(shader.inputs['IOR'].default_value-1.5)<1e-6
assert base.data.materials[0].node_tree.nodes['Principled BSDF'].inputs['Transmission Weight'].default_value==0.
assert abs(base.dimensions.z-.01)<1e-7
assert abs(base.location.z+base.dimensions.z/2)<1e-7
np.testing.assert_allclose(glass.dimensions[:],[.82,.26,.42],atol=1e-7)
for obj in [glass,base,scene.objects['Visual object: apple']]:
    projected=[world_to_camera_view(scene,scene.camera,obj.matrix_world@Vector(c)) for c in obj.bound_box]
    assert all(0<p.x<1 and 0<p.y<1 and p.z>0 for p in projected),obj.name
images=[im for im in bpy.data.images if im.source=='FILE']
assert len(images)==3 and all(im.packed_file for im in images)
Path(sys.argv[sys.argv.index('--')+1]).write_text(json.dumps({
    'closed_glass_sides':True,'solid_base_top_at_physical_floor':True,
    'recorded_wall_thickness_m':scene['wall_thickness_m'],
    'glass_outer_dimensions_m':list(glass.dimensions),
    'tank_and_apple_inside_camera':True,'apple_textures_packed':True,
    'framing_reference':scene['framing_reference']},indent=2)+'\n')
print('Studio geometry, glass, base and framing checks passed')
