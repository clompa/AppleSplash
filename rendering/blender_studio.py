"""Dark studio appearance: joined glass sides, opaque base and reflection lights."""
import json
from pathlib import Path
import bpy
from mathutils import Vector
from scene_layout import glass_tank_geometry


def configure_studio(scene, manifest, material_factory, box_factory):
    settings=json.loads((Path(__file__).parent/'presets/dark_studio.json').read_text())
    thickness=manifest.get('tank_boundary',{}).get('wall_thickness_m')
    if thickness is None:
        raise ValueError('Glass studio needs recorded wall thickness; reconstruct this frame again')
    tank=manifest['tank'];lo,hi=tank['min'],tank['max']
    width,height,depth=[b-a for a,b in zip(lo,hi)]
    for obj in list(scene.objects):
        if obj.name.startswith('Tank ') or obj.type=='LIGHT':
            data=obj.data; bpy.data.objects.remove(obj,do_unlink=True)
            if data.users==0:
                (bpy.data.meshes if isinstance(data,bpy.types.Mesh) else bpy.data.lights).remove(data)
    glass=material_factory('Tank glass',settings['glass'])
    base=material_factory('Tank base',settings['base'])
    vertices,faces=glass_tank_geometry(tank,thickness)
    mesh=bpy.data.meshes.new('Closed glass ring geometry')
    mesh.from_pydata(vertices.tolist(),[],faces.tolist());mesh.update()
    obj=bpy.data.objects.new('Glass sides',mesh);scene.collection.objects.link(obj)
    obj.data.materials.append(glass)
    box_factory('Solid tank base',((lo[0]+hi[0])/2,-(lo[2]+hi[2])/2,lo[1]-thickness/2),
                (width+2*thickness,depth+2*thickness,thickness),base)
    scale=max(width,height,depth)
    target=Vector(((lo[0]+hi[0])/2,-(lo[2]+hi[2])/2,(lo[1]+hi[1])/2))
    camera=scene.camera
    camera.location=target+scale*Vector((.5,-1.7,.85))
    camera.rotation_euler=(target-camera.location).to_track_quat('-Z','Y').to_euler()
    for name,offset,power,size_x,size_y in [
        ('Soft key',(-.7,-.8,1.1),300,1.2,.5),
        ('Glass rim',(.6,.8,1.),450,.2,1.1),
        ('Apple fill',(-1.,-.2,.5),80,.5,.8)]:
        bpy.ops.object.light_add(type='AREA',location=target+scale*Vector(offset))
        light=bpy.context.object;light.name=name
        light.data.energy=power*scale**2;light.data.shape='RECTANGLE'
        light.data.size=scale*size_x;light.data.size_y=scale*size_y
        light.rotation_euler=(target-light.location).to_track_quat('-Z','Y').to_euler()
    background=scene.world.node_tree.nodes['Background']
    background.inputs['Color'].default_value=(*settings['background'],1.)
    background.inputs['Strength'].default_value=settings['world_strength']
    scene.cycles.max_bounces=16;scene.cycles.transmission_bounces=16
    scene['studio_settings_json']=json.dumps(settings)
    materials=json.loads(scene['material_settings_json'])
    materials.update(tank_glass=settings['glass'],tank_base=settings['base'])
    scene['material_settings_json']=json.dumps(materials)
    scene['cutaway_hidden_walls']='none; four connected glass sides and opaque base'
    scene['wall_thickness_m']=thickness
    scene['visualization']='Dark studio; full glass tank; solid charcoal base'
