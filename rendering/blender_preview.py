"""Small CPU/GPU and appearance comparisons, reusing the approved scene builder.

blender --background --python-exit-code 1 --python rendering/blender_preview.py -- \
  FRAME_DIRECTORY --out NEW_DIRECTORY --device OPTIX [--water] [--repeat 2]
This tool changes no simulation/reconstruction inputs or saved Blender preferences.
"""
import argparse
import json
from pathlib import Path
import sys
import time
import bpy

# Reuse scene construction; only device selection and optional water shading differ.
sys.path.insert(0,str(Path(__file__).resolve().parent))
from blender_scene import create_scene,render_image,write_status


def configure_device(scene,backend):
    """Select an explicitly available Cycles device; do not silently fall back."""
    if backend == 'CPU':
        scene.cycles.device = 'CPU'
        return ['CPU (4 render threads)']
    preferences = bpy.context.preferences.addons['cycles'].preferences
    preferences.compute_device_type = backend
    preferences.refresh_devices()
    selected = []
    for device in preferences.devices:
        device.use = device.type == backend
        if device.use:
            selected.append(device.name)
    if not selected:
        raise RuntimeError(f'No {backend} device detected')
    scene.cycles.device = 'GPU'
    return selected


def main():
    """Time actual render calls separately from input loading and scene preparation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('frame',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--device',choices=['CPU','CUDA','OPTIX'],default='CPU')
    parser.add_argument('--water',action='store_true',help='Simple transmissive material instead of opaque blue')
    parser.add_argument('--repeat',type=int,default=1,help='Retain each repetition; first run can include kernel setup')
    args=parser.parse_args(sys.argv[sys.argv.index('--')+1:])
    if args.repeat < 1:
        parser.error('--repeat must be positive')
    frame,out=args.frame.resolve(),args.out.resolve()
    if out.is_relative_to(frame):
        parser.error('Outputs must be outside the source frame')
    out.mkdir(parents=True,exist_ok=False)
    state={'status':'preparing','source_frame':str(frame),'backend':args.device,
           'water_material':args.water,'repeat':args.repeat,'renders':[]}
    write_status(out,state)
    try:
        # Keep samples, lighting, camera and denoiser equal for device comparisons.
        start=time.perf_counter()
        scene=create_scene(frame,samples=32)
        state['devices']=configure_device(scene,args.device)
        scene.cycles.denoiser='OPENIMAGEDENOISE'
        scene.cycles.denoising_use_gpu=False
        state['scene_preparation_s']=time.perf_counter()-start
        if args.water:
            # Transmission and IOR provide a deliberately simple first water trial.
            shader=scene.objects['Water'].data.materials[0].node_tree.nodes['Principled BSDF']
            shader.inputs['Base Color'].default_value=(.92,.97,1.,1.)
            shader.inputs['Transmission Weight'].default_value=1.
            shader.inputs['IOR'].default_value=1.333
            shader.inputs['Roughness'].default_value=.08
        bpy.ops.wm.save_as_mainfile(filepath=str(out/'scene.blend'))

        # Repetitions expose first-render overhead; each image and timing is retained.
        for number in range(args.repeat):
            state.update(status='rendering',current_render=number)
            write_status(out,state)
            start=time.perf_counter()
            image=out/f'image_{number:03d}.png'
            render_image(scene,image)
            state['renders'].append({'image':image.name,'seconds':time.perf_counter()-start})
            write_status(out,state)
        state['status']='completed'
        write_status(out,state)
    except Exception as error:
        state.update(status='failed',error=str(error))
        write_status(out,state)
        raise


if __name__=='__main__':
    main()
