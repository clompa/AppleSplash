"""Render a saved autonomous prediction beside its matching physics recording.

No inference or teacher feedback happens here. Both views use identical times,
axes and speed colors. Failed rollouts stop at their last valid prediction.
Run through the project's analysis environment: uv run --frozen python ...
"""
import argparse
import itertools
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

from data import Trajectory
from physics import PhysicsDiagnostics, rotation_matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='Contains prediction.npz, evaluation.json, checkpoint_metadata.json')
    parser.add_argument('--teacher', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a new output path')
    prediction = np.load(args.directory/'prediction.npz')
    report = json.loads((args.directory/'evaluation.json').read_text())
    checkpoint = json.loads((args.directory/'checkpoint_metadata.json').read_text())
    teacher = Trajectory(args.teacher)
    physics = PhysicsDiagnostics.load(args.teacher.parent)
    if str(prediction['case']) != teacher.case['id'] or not np.array_equal(prediction['reference'], teacher.reference):
        parser.error('Prediction and teacher do not match')
    if str(prediction['mode']) != 'rollout' or not len(prediction['time']):
        parser.error('Expected a nonempty autonomous rollout')
    times = np.r_[0., prediction['time']]
    water = np.concatenate([teacher.water[:1], prediction['water']])
    bodies = np.concatenate([teacher.sphere[:1], prediction['sphere']])
    indices = [int(np.argmin(abs(teacher.time-t))) for t in times]
    if any(abs(teacher.time[j]-t)>1e-8 for j,t in zip(indices,times)):
        parser.error('Predictions must match saved teacher times exactly')
    figure = plt.figure(figsize=(12, 6.4), facecolor='white')
    figure.subplots_adjust(left=.01,right=.90,bottom=.10,top=.86,wspace=.03)
    axes = [figure.add_subplot(1,2,i+1,projection='3d') for i in range(2)]
    scatters, solids = [], []
    faces = np.asarray(physics.properties['faces'])
    for axis in axes:
        axis.set(xlim=(0,.32),ylim=(0,.32),zlim=(0,.4),xlabel='x (m)',ylabel='z (m)',zlabel='y (m)')
        axis.set_box_aspect([.32,.32,.4]);axis.view_init(elev=22,azim=-55)
        scatter=axis.scatter([],[],[],c=[],cmap='viridis',vmin=0,vmax=1,s=2,alpha=.30,depthshade=False)
        solid=Poly3DCollection([],facecolor='#f06a3e',edgecolor='#ba4924',linewidth=.15,alpha=.95)
        axis.add_collection3d(solid);scatters.append(scatter);solids.append(solid)
        corners=list(itertools.product([0,.32],[0,.32],[0,.4]))
        for a,b in itertools.combinations(corners,2):
            if sum(x!=y for x,y in zip(a,b))==1:
                axis.plot(*zip(a,b),color='#8295a4',alpha=.45,linewidth=.6)
    color_axis=figure.add_axes([.925,.22,.012,.48])
    figure.colorbar(scatters[0],cax=color_axis,label='Water speed (m/s), clipped at 1')
    heading=figure.suptitle('',fontsize=15,y=.98)
    footer=figure.text(.5,.025,'',ha='center',fontsize=10)
    figure.text(.5,.92,f'Validation drop 000 | checkpoint {checkpoint["step"]:,} | 0.5x playback',ha='center',fontsize=10)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    writer=FFMpegWriter(fps=12.5,codec='libx264',bitrate=2400,
                       extra_args=['-pix_fmt','yuv420p','-preset','veryfast','-threads','2','-movflags','+faststart'])
    with writer.saving(figure,str(args.output),dpi=100):
        for i,(t,j) in enumerate(zip(times,indices)):
            for k,(state,body) in enumerate([(teacher.water[j],teacher.sphere[j]),(water[i],bodies[i])]):
                positions=teacher.reference+state[:,:3]
                # Display physical y vertically: Matplotlib coordinates are x,z,y.
                scatters[k].set_offsets(positions[:,[0,2]])
                scatters[k].set_3d_properties(positions[:,1],zdir='z')
                scatters[k].set_array(np.linalg.norm(state[:,3:],axis=1))
                vertices=physics.vertices@rotation_matrix(body[6:10]).T+body[:3]
                solids[k].set_verts(vertices[faces][:,:,[0,2,1]])
            axes[0].set_title('DFSPH + Bullet (reference)',fontsize=12)
            axes[1].set_title('GAOT (autonomous prediction)',fontsize=12)
            heading.set_text(f'Physics vs learned rollout | simulation time {t:.2f} s')
            if i:
                metrics=report['frames'][i-1]
                footer.set_text(f'Water error: {metrics["water_position_rmse_m"]*1000:.1f} mm   |   '
                                f'Inside sphere: {metrics["predicted_fluid_centers_inside_mesh"]} water centers   |   '
                                'No teacher resets')
            else:
                footer.set_text('Both simulations start from the same physical initial state')
            writer.grab_frame()
            if i==0:figure.savefig(args.directory/'poster.png',dpi=100)
        if report['completed']:
            footer.set_text(footer.get_text()+'\nFull horizon reached; finite predictions can still be physically invalid.')
        else:
            reason=report['failure']
            footer.set_text(f'Prediction stopped at {reason["time"]:.2f} s: {reason["reason"]}\n'
                            'Showing last valid predicted state; no extrapolation or reset.')
        figure.savefig(args.directory/'final_frame.png',dpi=100)
        for _ in range(15):writer.grab_frame()
    plt.close(figure)
    print('Saved',args.output,flush=True)


if __name__=='__main__':
    main()
