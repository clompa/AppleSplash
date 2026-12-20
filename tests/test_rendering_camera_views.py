import unittest
import numpy as np
from rendering.camera_views import frontal_camera


class CameraTests(unittest.TestCase):
    def test_front_is_level_and_fits_initial_apple_and_tank(self):
        low=np.array([-.01,-.33,-.01]);high=np.array([.41,.01,.485])
        spec=frontal_camera(low,high,16/9,-.16,.68)
        self.assertEqual(spec['location'][0],spec['target'][0])
        self.assertEqual(spec['location'][2],spec['target'][2])
        self.assertLess(spec['location'][1],low[1])
        self.assertGreater(spec['ortho_scale'],high[0]-low[0])
        self.assertGreater(spec['ortho_scale']/(16/9),high[2]-low[2])
        self.assertAlmostEqual(spec['target'][0],.2)

    def test_invalid_bounds_fail(self):
        for low,high in [([0,0,0],[0,1,1]),([0,0,float('nan')],[1,1,1])]:
            with self.assertRaises(ValueError):frontal_camera(low,high,16/9,0,1)
