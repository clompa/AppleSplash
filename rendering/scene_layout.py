"""Shared simulation-to-Blender basis and native tank layout, without bpy."""
import numpy as np
import os


def render_threads(value=None):
    """Use an explicit limit or the Slurm allocation, retaining four locally."""
    count = int(os.environ.get('SLURM_CPUS_PER_TASK','4')) if value is None else value
    if type(count) is not int or count < 1:
        raise ValueError('Render threads must be a positive integer')
    return count


def simulation_to_blender(points):
    """Proper rotation (x,y,z) -> (x,-z,y); input lengths stay in metres."""
    points = np.asarray(points, dtype=float)
    return points[..., [0, 2, 1]] * [1., -1., 1.]


def native_tank_layout(tank, thickness=None):
    """Five physical walls; two camera-facing walls hidden for a cutaway view."""
    low, high = np.asarray(tank['min'], float), np.asarray(tank['max'], float)
    if (low.shape != (3,) or high.shape != (3,) or
            not np.isfinite([low, high]).all() or np.any(high <= low)):
        raise ValueError('Native tank needs finite ordered 3D bounds')
    size = high - low
    thickness = size.max() * .02 if thickness is None else thickness
    if not np.isfinite(thickness) or thickness <= 0:
        raise ValueError('Wall thickness must be finite and positive')
    walls = []
    for axis, sign, name, hidden in [(1,-1,'Tank bottom',False),
                                    (0,-1,'Tank left',False),(0,1,'Tank right',True),
                                    (2,-1,'Tank back',False),(2,1,'Tank front',True)]:
        center = (low + high) / 2
        center[axis] = (low[axis] if sign < 0 else high[axis]) + sign * thickness/2
        dimensions = size.copy()
        dimensions[axis] = thickness
        walls.append({'name': name, 'center': simulation_to_blender(center).tolist(),
                      'size': dimensions[[0,2,1]].tolist(), 'hidden': hidden})
    return walls


def glass_tank_geometry(tank, thickness):
    """One closed four-sided glass ring: shared corners, no overlapping panes."""
    native_tank_layout(tank, thickness)
    lo, hi = np.asarray(tank['min'],float), np.asarray(tank['max'],float)
    outer=[(lo[0]-thickness,lo[2]-thickness),(hi[0]+thickness,lo[2]-thickness),
           (hi[0]+thickness,hi[2]+thickness),(lo[0]-thickness,hi[2]+thickness)]
    inner=[(lo[0],lo[2]),(hi[0],lo[2]),(hi[0],hi[2]),(lo[0],hi[2])]
    vertices=np.array([[x,y,z] for y,ring in [(lo[1],outer),(lo[1],inner),
                                            (hi[1],outer),(hi[1],inner)] for x,z in ring])
    faces=[]
    for i in range(4):
        j=(i+1)%4
        for a,b,c,d in [(i,i+8,j+8,j),(i+4,j+4,j+12,i+12),
                         (i+8,i+12,j+12,j+8),(i,j,j+4,i+4)]:
            faces.extend([[a,b,c],[a,c,d]])
    return simulation_to_blender(vertices), np.asarray(faces,int)
