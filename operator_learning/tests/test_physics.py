"""Analytical checks for energy, rotated inertia and convex-mesh intrusion."""
import copy
import itertools
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from physics import PhysicsDiagnostics, file_hash


def box_properties():
    vertices = list(itertools.product([-.5, .5], [-1, 1], [-1.5, 1.5]))
    faces = [[0, 1, 3], [0, 3, 2], [4, 6, 7], [4, 7, 5],
             [0, 4, 5], [0, 5, 1], [2, 3, 7], [2, 7, 6],
             [0, 2, 6], [0, 6, 4], [1, 5, 7], [1, 7, 3]]
    return {'schema_version': 1, 'vertices_body_m': vertices, 'faces': faces,
            'sphere_mass_kg': 2, 'sphere_inertia_body_kg_m2': np.diag([1, 2, 3]).tolist(),
            'particle_mass_kg': .5, 'gravity_m_s2': [0, -10, 0],
            'tank_min_m': [0, 1, 0], 'tank_max_m': [2, 5, 3]}


class PhysicsTests(unittest.TestCase):
    def test_grid_metrics_ignore_particle_order_but_detect_changed_flow_and_distribution(self):
        physics = PhysicsDiagnostics(box_properties())
        positions = np.array([[.2, 2, .2], [.4, 2.5, .5], [.6, 3, .8]])
        velocity = np.array([[1., 0, 0], [0, 1, 0], [0, 0, 1]])
        same = physics.grid_metrics(positions[::-1], velocity[::-1], positions, velocity)
        self.assertAlmostEqual(same['smoothed_mass_grid_l1'], 0)
        self.assertAlmostEqual(same['momentum_grid_rmse_kg_m2_s'], 0)
        changed = physics.grid_metrics(positions+[.4, 0, 0], 2*velocity, positions, velocity)
        self.assertGreater(changed['smoothed_mass_grid_l1'], 0)
        self.assertGreater(changed['momentum_grid_rmse_kg_m2_s'], 0)
    def test_energy_uses_world_omega_body_inertia_and_the_tank_potential_reference(self):
        physics = PhysicsDiagnostics(box_properties())
        # A 90-degree z rotation turns world x angular velocity into body -y.
        body = np.array([0, 3, 0, 2, 0, 0, np.sqrt(.5), 0, 0, np.sqrt(.5), 1, 0, 0])
        result = physics.measure([[0, 2, 0]], [[0, 2, 0]], body)
        self.assertAlmostEqual(result['fluid_kinetic_energy_j'], 1)
        self.assertAlmostEqual(result['rigid_kinetic_energy_j'], 5)
        self.assertAlmostEqual(result['coupled_potential_energy_j'], 45)
        self.assertAlmostEqual(result['coupled_total_energy_j'], 51)

    def test_rotated_physical_mesh_not_its_unrotated_bounds(self):
        physics = PhysicsDiagnostics(box_properties())
        body = np.array([0, 3, 0, 0, 0, 0, np.sqrt(.5), 0, 0, np.sqrt(.5), 0, 0, 0])
        result = physics.measure([[.8, 3, 0], [1.1, 3, 0]], np.zeros((2, 3)), body)
        self.assertEqual(result['fluid_centers_inside_mesh'], 1)
        self.assertAlmostEqual(result['max_mesh_penetration_m'], .2)

    def test_nonconvex_mesh_and_changed_metadata_are_rejected(self):
        properties = box_properties()
        bad = copy.deepcopy(properties)
        bad['vertices_body_m'][7] = [0, 0, 0]
        with self.assertRaisesRegex(ValueError, 'convex'):
            PhysicsDiagnostics(bad)
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            path = root / 'physics.json'
            path.write_text(json.dumps(properties))
            (root / 'physics.sha256').write_text(file_hash(path))
            PhysicsDiagnostics.load(root)
            path.write_text(path.read_text() + ' ')
            with self.assertRaisesRegex(ValueError, 'checksum'):
                PhysicsDiagnostics.load(root)


if __name__ == '__main__':
    unittest.main()
