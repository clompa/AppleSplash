"""Blender integration: glTF UVs, textures, physical alignment and pose updates."""
import json
from pathlib import Path
import sys
import numpy as np
import bpy
from mathutils.kdtree import KDTree

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'rendering'))
from blender_scene import create_scene, load_rigid_meshes
from rigid_objects import world_meshes
from scene_layout import simulation_to_blender

frame,out=[Path(p).resolve() for p in sys.argv[sys.argv.index('--')+1:]]
manifest=json.loads((frame/'manifest.json').read_text())
scene=create_scene(frame)
def check(records):
    bpy.context.view_layer.update()
    _,physical,_=world_meshes(frame,records)[0]
    target=simulation_to_blender(physical)
    tree=KDTree(len(target))
    for i,p in enumerate(target):tree.insert(p.tolist(),i)
    tree.balance()
    obj=bpy.data.objects['Visual object: apple']
    error=max(tree.find(obj.matrix_world@v.co)[2] for v in obj.data.vertices)
    assert error<1e-7,error
    assert obj.data.uv_layers
    images={node.image.name for mat in obj.data.materials for node in mat.node_tree.nodes
            if node.type=='TEX_IMAGE' and node.image}
    assert len(images)==3,images
    shader=obj.data.materials[0].node_tree.nodes.get('Principled BSDF')
    assert all(shader.inputs[name].is_linked for name in ['Base Color','Roughness','Normal'])
    expected=records[0].get('appearance',{}).get('base_color_multiplier')
    if expected is not None:
        tint=obj.data.materials[0].node_tree.nodes['Appearance color multiplier']
        np.testing.assert_allclose(tint.inputs[2].default_value[:3],expected,atol=1e-6)
    return error,sorted(images)
error,images=check(manifest['objects'])
count=(len(bpy.data.objects),len(bpy.data.meshes),len(bpy.data.images))
changed=json.loads(json.dumps(manifest['objects']))
changed[0]['position_m']=[.1,.15,.11]
changed[0]['orientation_wxyz']=[float(np.cos(.4)),0,float(np.sin(.4)),0]
load_rigid_meshes(frame,changed,bpy.data.materials['Default solid'])
rotated_error,_=check(changed)
assert count==(len(bpy.data.objects),len(bpy.data.meshes),len(bpy.data.images))
out.write_text(json.dumps({'max_static_alignment_error_m':error,
    'max_rotated_alignment_error_m':rotated_error,'uv_layers_preserved':True,
    'texture_images':images,'pose_update_reuses_visual_asset':True},indent=2)+'\n')
print('Textured apple alignment and texture checks passed')
