"""Blender basis and physical tank bounds without importing bpy."""
import unittest
import numpy as np
from rendering.scene_layout import simulation_to_blender, native_tank_layout, glass_tank_geometry


class SceneLayoutTests(unittest.TestCase):
    def test_basis_is_proper_rotation_and_preserves_lengths(self):
        matrix = simulation_to_blender(np.eye(3)).T
        np.testing.assert_allclose(matrix.T @ matrix, np.eye(3))
        self.assertAlmostEqual(np.linalg.det(matrix), 1.)
        np.testing.assert_allclose(simulation_to_blender([1,2,3]), [1,-3,2])

    def test_shifted_tank_walls_extend_outward_from_physical_bounds(self):
        lo, hi = np.array([.1,.2,.3]), np.array([.5,.7,.9])
        walls = native_tank_layout({'min':lo.tolist(), 'max':hi.tolist()})
        self.assertEqual(len(walls), 5)
        self.assertEqual(sum(w['hidden'] for w in walls), 2)
        bottom = next(w for w in walls if w['name']=='Tank bottom')
        self.assertAlmostEqual(bottom['center'][2] + bottom['size'][2]/2, lo[1])
        left = next(w for w in walls if w['name']=='Tank left')
        self.assertAlmostEqual(left['center'][0] + left['size'][0]/2, lo[0])
        front = next(w for w in walls if w['name']=='Tank front')
        self.assertAlmostEqual(front['center'][1] + front['size'][1]/2, -hi[2])

    def test_invalid_native_tank_bounds_fail(self):
        for lo,hi in [([0,0],[1,1]),([0,0,0],[0,1,1]),([0,0,0],[1,float('nan'),1])]:
            with self.assertRaises(ValueError):
                native_tank_layout({'min':lo,'max':hi})

    def test_glass_ring_is_closed_and_has_correct_outward_volume(self):
        tank={'min':[.1,.2,.3],'max':[.9,.62,.54]}
        t=.01
        v,f=glass_tank_geometry(tank,t)
        edges=np.sort(np.vstack((f[:,[0,1]],f[:,[1,2]],f[:,[2,0]])),axis=1)
        _,counts=np.unique(edges,axis=0,return_counts=True)
        self.assertTrue(np.all(counts==2))
        triangles=(v-v.mean(axis=0))[f]
        volume=np.einsum('ij,ij->i',triangles[:,0],np.cross(triangles[:,1],triangles[:,2])).sum()/6
        self.assertAlmostEqual(volume,((.8+2*t)*(.24+2*t)-.8*.24)*.42)
        np.testing.assert_allclose(v.min(axis=0),[.09,-.55,.2])
        np.testing.assert_allclose(v.max(axis=0),[.91,-.29,.62])
        walls=native_tank_layout(tank,t)
        self.assertAlmostEqual(walls[0]['size'][2],t)

    def test_glass_ring_rejects_nonpositive_thickness(self):
        for t in [0,-.01,float('nan')]:
            with self.assertRaises(ValueError):
                glass_tank_geometry({'min':[0,0,0],'max':[1,1,1]},t)
