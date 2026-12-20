"""Compare saved NN particle clouds with the teacher, using actual saved times.

Run through `uv run --frozen python` for the existing Matplotlib environment.
This module needs NumPy/Matplotlib only, not the ML GPU environment.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np

from data import Trajectory
from physics import PhysicsDiagnostics, rotation_matrix


def draw(axis, positions, velocities, body, physics, title):
    # Display x/z horizontally and physical y vertically (the simulator is y-up).
    speed = np.linalg.norm(velocities, axis=1)
    points = axis.scatter(positions[:, 0], positions[:, 2], positions[:, 1],
                          c=speed, cmap='viridis', vmin=0, vmax=1, s=2, alpha=.5,
                          depthshade=False, rasterized=True)
    vertices = physics.vertices @ rotation_matrix(body[6:10]).T + body[:3]
    faces = np.asarray(physics.properties['faces'])
    triangles = vertices[faces][:, :, [0, 2, 1]]
    axis.add_collection3d(Poly3DCollection(triangles, facecolor='tomato', alpha=.8, linewidth=.1))
    outside = np.any((positions < 0) | (positions > [.32, .4, .32]), axis=1).sum()
    body_outside = np.any((vertices < 0) | (vertices > [.32, .4, .32]))
    inside = physics.measure(positions, velocities, body)['fluid_centers_inside_mesh']
    diagnostics = []
    if outside:
        diagnostics.append(f'{outside} water points outside tank')
    if body_outside:
        diagnostics.append('sphere extends outside tank')
    if inside:
        diagnostics.append(f'{inside} water points inside sphere')
    axis.set_title('\n'.join([title, *diagnostics]), fontsize=9)
    axis.set(xlim=(0, .32), ylim=(0, .32), zlim=(0, .4), xlabel='x (m)', ylabel='z (m)', zlabel='y (m)')
    axis.set_box_aspect([.32, .32, .4])
    axis.view_init(elev=22, azim=-55)
    return points


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prediction', type=Path, help='NPZ from evaluate.py --save-predictions')
    parser.add_argument('--teacher', type=Path, required=True, help='Matching exported case directory')
    parser.add_argument('--times', nargs='+', type=float, default=[.1, .24, .5])
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Refusing to overwrite a plot')
    predicted = np.load(args.prediction)
    if not len(predicted['time']):
        parser.error('This prediction failed before producing a saved state')
    teacher = Trajectory(args.teacher)
    if str(predicted['case']) != teacher.case['id'] or not np.array_equal(predicted['reference'], teacher.reference):
        parser.error('Prediction and teacher reference/case do not match')
    physics = PhysicsDiagnostics.load(args.teacher.parent)
    count = len(args.times)
    figure = plt.figure(figsize=(4*count, 7), constrained_layout=True)
    for column, requested in enumerate(args.times):
        i = int(np.argmin(abs(predicted['time']-requested)))
        j = int(np.argmin(abs(teacher.time-requested)))
        if abs(predicted['time'][i]-requested) > 1e-8 or abs(teacher.time[j]-requested) > 1e-8:
            parser.error(f'Time {requested} was not saved; use actual prediction times')
        for row, water, body, label in [
                (0, teacher.water[j], teacher.sphere[j], 'DFSPH + Bullet'),
                (1, predicted['water'][i], predicted['sphere'][i], str(predicted['mode']))]:
            axis = figure.add_subplot(2, count, row*count+column+1, projection='3d')
            points = draw(axis, teacher.reference+water[:, :3], water[:, 3:], body, physics,
                          f'{label} at {requested:.2f} s')
    figure.colorbar(points, ax=figure.axes, shrink=.6, label='Speed (m/s), clipped at 1')
    role = 'calibration debug' if teacher.case['split'] == 'calibration' else teacher.case['split']
    figure.suptitle(teacher.case['id'] + ' — ' + role)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(args.output, dpi=140)
    plt.close(figure)


if __name__ == '__main__':
    main()
