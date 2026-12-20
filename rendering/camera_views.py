"""Optional camera-only export views; keep the approved studio view as default."""
import math
import numpy as np


def frontal_camera(low, high, aspect, tank_center_depth, distance):
    """Fit first-state solid/tank bounds, looking horizontally along Blender +Y."""
    low, high = np.asarray(low,dtype=float), np.asarray(high,dtype=float)
    if (low.shape!=(3,) or high.shape!=(3,) or not np.isfinite([low,high]).all()
            or np.any(high<=low) or not math.isfinite(aspect) or aspect<=0
            or not math.isfinite(distance) or distance<=0 or not math.isfinite(tank_center_depth)):
        raise ValueError('Need finite ordered 3D bounds and positive aspect/distance')
    center=(low+high)/2
    target=[float(center[0]),float(tank_center_depth),float(center[2])]
    return dict(location=[target[0],target[1]-distance,target[2]],target=target,
                ortho_scale=float(max(high[0]-low[0],(high[2]-low[2])*aspect)*1.08),
                description='Straight-on horizontal view through front glass; fitted to initial tank and solid bounds')


def apply_camera_view(scene, manifest, view):
    if view=='studio':
        return dict(view='studio')
    if view!='front':
        raise ValueError('Unknown camera view')
    import bpy
    from mathutils import Vector
    bpy.context.view_layer.update()
    corners=np.array([tuple(obj.matrix_world@Vector(corner))
                      for obj in scene.objects if obj.type=='MESH' and not obj.hide_render
                      and obj.name!='Water' for corner in obj.bound_box])
    lo,hi=manifest['tank']['min'],manifest['tank']['max']
    aspect=scene.render.resolution_x*scene.render.pixel_aspect_x/(scene.render.resolution_y*scene.render.pixel_aspect_y)
    spec=frontal_camera(corners.min(axis=0),corners.max(axis=0),aspect,
                        -(lo[2]+hi[2])/2,1.7*max(b-a for a,b in zip(lo,hi)))
    camera=scene.camera;camera.location=Vector(spec['location'])
    camera.rotation_euler=(Vector(spec['target'])-camera.location).to_track_quat('-Z','Y').to_euler()
    camera.data.type='ORTHO';camera.data.ortho_scale=spec['ortho_scale']
    bpy.context.view_layer.update()
    return spec|dict(view='front',camera_matrix=[list(row) for row in camera.matrix_world])
