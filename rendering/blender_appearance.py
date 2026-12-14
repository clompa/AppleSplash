"""Blender glTF appearance import, retaining UVs/materials and cached rigid visuals."""
from pathlib import Path
import bpy
from mathutils import Matrix
import numpy as np
from appearance import checked_files
from rigid_objects import pose_arrays
from scene_layout import simulation_to_blender


def load_textured_object(root, record):
    appearance = record['appearance']
    checked_files(root, appearance)
    name = 'Visual object: '+record['id']
    obj = bpy.data.objects.get(name)
    if obj is None:
        before = set(bpy.data.objects)
        bpy.ops.import_scene.gltf(filepath=str(Path(root)/appearance['visual_scene']))
        imported = set(bpy.data.objects)-before
        meshes = [item for item in imported if item.type=='MESH']
        if len(meshes)!=1 or len(imported)!=1:
            raise ValueError('This appearance path currently requires a single-mesh glTF scene')
        obj = meshes[0]
        obj.name = name
        obj['recorded_rigid_object'] = True
        obj['appearance_profile'] = appearance['profile_sha256']
        obj['visual_base_matrix'] = [v for row in obj.matrix_world for v in row]
        if not obj.data.uv_layers or not obj.data.materials:
            raise ValueError('Textured appearance must retain UV coordinates and materials')
        tint=np.asarray(appearance.get('base_color_multiplier',[1.,1.,1.]),float)
        if tint.shape!=(3,) or not np.isfinite(tint).all() or np.any(tint<0) or np.any(tint>1):
            raise ValueError('Appearance color multiplier must have three values in [0,1]')
        for material in obj.data.materials:
            nodes=material.node_tree.nodes;links=material.node_tree.links
            shader=nodes.get('Principled BSDF');base_color=shader.inputs['Base Color']
            if base_color.is_linked:
                source=base_color.links[0].from_socket
                multiply=nodes.new('ShaderNodeMixRGB');multiply.name='Appearance color multiplier'
                multiply.blend_type='MULTIPLY';multiply.inputs[0].default_value=1.
                multiply.inputs[2].default_value=(*tint.tolist(),1.)
                links.new(source,multiply.inputs[1]);links.new(multiply.outputs[0],base_color)
            else:
                base_color.default_value=(*[a*b for a,b in zip(base_color.default_value[:3],tint)],1.)
    if obj.get('appearance_profile') != appearance['profile_sha256']:
        raise ValueError('Cached visual object has a different appearance profile')
    position, rotation = pose_arrays(record['position_m'], record['orientation_wxyz'])
    source_to_body = np.asarray(record['source_to_body'], float)
    if source_to_body.shape!=(4,4) or not np.isfinite(source_to_body).all():
        raise ValueError('Appearance requires a finite source-to-body transform')
    basis = np.eye(4)
    basis[:3,:3] = simulation_to_blender(np.eye(3)).T
    pose = np.eye(4)
    pose[:3,:3], pose[:3,3] = rotation, position
    base = list(obj['visual_base_matrix'])
    # Blender's glTF importer already converts source Y-up into Blender Z-up.
    # Conjugate our source/body/world transform, applying that basis just once.
    obj.matrix_world = Matrix((basis @ pose @ source_to_body @ np.linalg.inv(basis)).tolist()) @ Matrix(
        [base[i:i+4] for i in range(0,16,4)])
    return obj
