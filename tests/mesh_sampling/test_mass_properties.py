"""Analytic solids, frame/scaling laws, and rejection of unusable mass tensors."""
from dataclasses import replace
import unittest
from unittest.mock import PropertyMock, patch
import numpy as np
import trimesh
from mesh_sampling.mass_properties import compute_mass_properties


class MassPropertiesTests(unittest.TestCase):
    def setUp(self):
        self.mesh = trimesh.creation.box(extents=[.1, .06, .08])

    def compute(self, mesh=None):
        mesh = self.mesh if mesh is None else mesh
        return compute_mass_properties(mesh.vertices, mesh.faces)

    def test_box_matches_analytic_uniform_solid(self):
        result = self.compute()
        mass = .1 * .06 * .08  # density 1 kg/m³
        expected = mass / 12 * np.diag([.06**2 + .08**2, .1**2 + .08**2,
                                       .1**2 + .06**2])
        self.assertAlmostEqual(result['volume_m3'], mass, places=15)
        self.assertEqual(result['mass_reference_kg'], result['volume_m3'])
        self.assertEqual(result['reference_density_kg_m3'], 1.)
        self.assertEqual(result['frame'], 'body_com')
        self.assertEqual(result['inertia_about'], 'physical_center_of_mass')
        np.testing.assert_allclose(result['center_of_mass_m'], 0, atol=1e-15)
        np.testing.assert_allclose(result['inertia_reference_kg_m2'], expected, rtol=1e-13, atol=1e-21)

    def test_rotation_preserves_full_tensor_in_body_axes(self):
        rotation = trimesh.transformations.rotation_matrix(.7, [1, 2, 3])[:3, :3]
        rotated = self.mesh.copy()
        rotated.vertices = rotated.vertices @ rotation.T
        original = np.asarray(self.compute()['inertia_reference_kg_m2'])
        actual = np.asarray(self.compute(rotated)['inertia_reference_kg_m2'])
        np.testing.assert_allclose(actual, rotation @ original @ rotation.T, rtol=1e-12, atol=1e-21)
        self.assertGreater(abs(actual[0, 1]), 1e-10)

    def test_uniform_scaling_uses_cubic_volume_and_fifth_power_inertia(self):
        before = self.compute()
        scaled = self.mesh.copy()
        scaled.apply_scale(2.)
        after = self.compute(scaled)
        self.assertAlmostEqual(after['volume_m3'] / before['volume_m3'], 8.)
        np.testing.assert_allclose(after['inertia_reference_kg_m2'],
                                   32 * np.asarray(before['inertia_reference_kg_m2']),
                                   rtol=1e-13, atol=1e-21)

    def test_sphere_symmetry_and_convergence_to_analytic_sphere(self):
        radius = .05
        exact_mass = 4/3 * np.pi * radius**3
        exact_inertia = 2/5 * exact_mass * radius**2
        errors = []
        for subdivisions in (1, 2, 3):
            mesh = trimesh.creation.icosphere(subdivisions=subdivisions, radius=radius)
            result = self.compute(mesh)
            tensor = np.asarray(result['inertia_reference_kg_m2'])
            np.testing.assert_allclose(tensor, np.eye(3) * tensor[0, 0], rtol=1e-12, atol=1e-20)
            errors.append(abs(tensor[0, 0] / exact_inertia - 1))
        self.assertGreater(errors[0], errors[1])
        self.assertGreater(errors[1], errors[2])
        self.assertLess(errors[2], .02)

    def test_open_reversed_and_uncentered_meshes_fail(self):
        opened = trimesh.Trimesh(self.mesh.vertices, self.mesh.faces[:-1], process=False)
        reversed_mesh = self.mesh.copy()
        reversed_mesh.invert()
        translated = self.mesh.copy()
        translated.apply_translation([1, 2, 3])
        for mesh in (opened, reversed_mesh, translated):
            with self.subTest(mesh=mesh), self.assertRaises(ValueError):
                self.compute(mesh)

    def test_nonfinite_asymmetric_and_nonphysical_backend_tensors_fail(self):
        good = self.mesh.mass_properties
        invalid = [replace(good, volume=float('nan')),
                   replace(good, center_mass=np.array([np.nan, 0, 0])),
                   replace(good, mass=-1.),
                   replace(good, inertia=np.full((3, 3), np.inf)),
                   replace(good, inertia=np.array([[1., .5, 0], [0, 1, 0], [0, 0, 1]])),
                   replace(good, inertia=np.diag([-1., 1, 1])),
                   replace(good, inertia=np.diag([0., 1, 1])),
                   replace(good, inertia=np.diag([1., 1, 3]))]
        for properties in invalid:
            with self.subTest(properties=properties):
                with patch.object(trimesh.Trimesh, 'mass_properties', new_callable=PropertyMock,
                                  return_value=properties):
                    with self.assertRaises(ValueError):
                        self.compute()


if __name__ == '__main__':
    unittest.main()
