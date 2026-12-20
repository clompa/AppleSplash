"""Lightweight 3D particle/physical-solid MP4 directly from a finished recording."""
import argparse
import bisect
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import tarfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import imageio_ffmpeg

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from rendering.reconstruction import read_obj
from rendering.rigid_objects import pose_arrays


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def comparable(config):
    result = json.loads(json.dumps(config))
    for body in result['scene'].get('objects', []):
        body.pop('asset', None)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--fps', type=int, default=25)
    parser.add_argument('--expected-config', type=Path)
    parser.add_argument('--archive', type=Path)
    args = parser.parse_args()
    if args.fps <= 0:
        parser.error('FPS must be positive')
    root, out = args.records.resolve(), args.out.resolve()
    if out.is_relative_to(root):
        parser.error('Preview output must be outside the recording')
    config = json.loads((root/'config.json').read_text())
    summary = json.loads((root/'summary.json').read_text())
    if config['dimension'] != 3 or summary['status'] != 'completed':
        raise ValueError('Select a completed native 3D recording')
    if args.expected_config and comparable(config) != comparable(json.loads(args.expected_config.read_text())):
        raise ValueError('Recorded numerical config differs from the requested batch config')
    with (root/'frames.csv').open() as stream:
        frames = list(csv.DictReader(stream))
    times = [float(row['time']) for row in frames]
    if not times or not np.isfinite(times).all() or any(b <= a for a,b in zip(times,times[1:])):
        raise ValueError('Invalid frame timestamps')
    out.mkdir(parents=True, exist_ok=False)
    state = dict(status='preparing',records=str(root),fps=args.fps,resolution=[1280,720],
                 duration_s=times[-1]-times[0],saved_frames=len(frames),completed_frames=0,
                 config_sha256=digest(root/'config.json'),summary=summary,
                 numerical_config_matches_batch=bool(args.expected_config),
                 visualization='Blue fluid particles, red physical apple, tank outline; no reconstructed surface or Blender',
                 view='fixed tank-focused orthographic camera, similar direction to studio; off-camera counts reported')
    def save():
        temp=out/'status.tmp';temp.write_text(json.dumps(state,indent=2)+'\n');temp.replace(out/'status.json')
    save()
    try:
        if args.archive:
            expected=args.archive.with_name(args.archive.name+'.sha256').read_text().split()[0]
            actual=digest(args.archive)
            if expected != actual:
                raise ValueError('Archive checksum mismatch')
            # Check the extracted recording against archived identity/coverage and
            # the first/last particle frames without unpacking another full copy.
            needed={'config.json','summary.json','frames.csv',frames[0]['file'],frames[-1]['file']}
            for body in config['scene'].get('objects',[]):
                if body.get('shape')=='mesh':
                    needed.add(body['asset'])
                    needed.add(str(Path(body['asset']).parent/'physical_mesh.obj'))
            matched=[]
            with tarfile.open(args.archive,'r|gz') as archive:
                for member in archive:
                    marker='/records/'
                    if marker not in member.name or not member.isfile():
                        continue
                    suffix=member.name.split(marker,1)[1]
                    if suffix in needed:
                        content=archive.extractfile(member).read()
                        if hashlib.sha256(content).hexdigest()!=digest(root/suffix):
                            raise ValueError('Extracted recording differs from archive: '+suffix)
                        matched.append(suffix)
                        if set(matched)==needed:
                            break
            if set(matched)!=needed:
                raise ValueError('Required recording files missing from archive')
            state['archive_verification']=dict(path=str(args.archive),sha256=actual,matching_files=matched)
            save()
        meshes={}
        for body in config['scene'].get('objects',[]):
            if body['shape']!='mesh':
                raise ValueError('This preview supports recorded mesh solids')
            asset=(root/body['asset']).resolve()
            path=asset.parent/'physical_mesh.obj'
            meshes[body['id']]=read_obj(path)
        lo,hi=np.asarray(config['scene']['tank']['min']),np.asarray(config['scene']['tank']['max'])
        fig=plt.figure(figsize=(12.8,7.2),dpi=100,facecolor='white')
        ax=fig.add_subplot(111,projection='3d',facecolor='white')
        fig.subplots_adjust(left=0,right=1,bottom=.06,top=.9)
        ax.set(xlim=(lo[0]-.035,hi[0]+.035),ylim=(-hi[2]-.035,-lo[2]+.035),
               zlim=(lo[1]-.035,hi[1]+.035))
        ax.set_box_aspect((hi-lo)[[0,2,1]])
        ax.set_proj_type('ortho');ax.view_init(elev=25.6,azim=-73.6);ax.set_axis_off()
        vertices=np.array([[x,-z,y] for y in (lo[1],hi[1])
                           for x,z in ((lo[0],lo[2]),(hi[0],lo[2]),(hi[0],hi[2]),(lo[0],hi[2]))])
        edges=[(i,(i+1)%4) for i in range(4)]+[(i+4,(i+1)%4+4) for i in range(4)]+[(i,i+4) for i in range(4)]
        for a,b in edges:
            ax.plot(*vertices[[a,b]].T,c='#495d6a',lw=1,alpha=.75)
        points=ax.scatter([],[],[],s=5,c='#188ed1',alpha=.28,linewidths=0,depthshade=False)
        solids={}
        for name in meshes:
            artist=Poly3DCollection([],facecolors='#d14332',edgecolors='none',alpha=1)
            ax.add_collection3d(artist);solids[name]=artist
        fig.suptitle(root.parent.name+' — particle preview',fontsize=15,y=.96)
        label=fig.text(.5,.055,'',ha='center',fontsize=12)
        matplotlib.rcParams['animation.ffmpeg_path']=imageio_ffmpeg.get_ffmpeg_exe()
        writer=FFMpegWriter(fps=args.fps,codec='libx264',extra_args=['-pix_fmt','yuv420p','-crf','18','-threads','2'])
        count=max(1,math.ceil((times[-1]-times[0])*args.fps-1e-9));state['total_frames']=count
        state['status']='encoding';save();mapping=[]
        with writer.saving(fig,str(out/'video.mp4'),dpi=100):
            for n in range(count):
                target=times[0]+n/args.fps
                index=max(0,bisect.bisect_right(times,target+1e-9)-1)
                path=(root/frames[index]['file']).resolve()
                if not path.is_relative_to(root):raise ValueError('Invalid frame path')
                with path.open() as stream:
                    header=stream.readline().strip().split(',')
                    xyz=np.loadtxt(stream,delimiter=',',usecols=[header.index(k) for k in ('x','y','z')],ndmin=2)
                points._offsets3d=(xyz[:,0],-xyz[:,2],xyz[:,1])
                body_file=path.with_name(path.stem+'_bodies.json')
                bodies=json.loads(body_file.read_text());assert abs(bodies['time']-times[index])<1e-9
                for body in bodies['bodies']:
                    if body['id'] not in meshes:continue
                    v,f=meshes[body['id']];position,rotation=pose_arrays(body['position'],body['orientation'])
                    world=v@rotation.T+position;world=world[:,[0,2,1]];world[:,1]*=-1
                    solids[body['id']].set_verts(world[f])
                outside=np.any((xyz<lo-.035)|(xyz>hi+.035),axis=1)
                label.set_text(f't = {times[index]:.3f} s / {times[-1]:.1f} s   |   {len(xyz):,} particles   |   off-camera: {outside.sum()}   |   1× speed')
                writer.grab_frame()
                if n in (0,count//2):fig.savefig(out/('first.png' if n==0 else 'middle.png'),dpi=100)
                mapping.append(dict(movie_time_s=n/args.fps,saved_time_s=times[index],source_frame=str(path)))
                state['completed_frames']=n+1
                if n%10==0:save();print(f'Preview {n+1}/{count}',flush=True)
        plt.close(fig)
        encoded,duration=imageio_ffmpeg.count_frames_and_secs(str(out/'video.mp4'))
        if encoded!=count or abs(duration-count/args.fps)>.001:raise ValueError('Encoded preview timing differs')
        (out/'frame_mapping.json').write_text(json.dumps(mapping,indent=2)+'\n')
        (out/'config.json').write_text(json.dumps(config,indent=2)+'\n')
        state.update(status='completed',encoded_duration_s=duration,video_sha256=digest(out/'video.mp4'))
    except Exception as error:
        state.update(status='failed',error=str(error));raise
    finally:save()


if __name__=='__main__':
    main()
