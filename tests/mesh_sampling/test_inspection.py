"""Known geometry, malformed input, and asset reuse checks; no graphics required."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import trimesh
from mesh_sampling.asset_io import inspection_asset
from mesh_sampling.config import Request
from mesh_sampling.fixtures import generate
from mesh_sampling.mesh_io import inspect, load_obj, write_obj


class InspectionTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        generate(self.root / 'sources')
        self.path = self.root / 'sources/box/request.json'

    def request(self, **changes):
        data = json.loads(self.path.read_text())
        data.update(changes)
        self.path.write_text(json.dumps(data))
        return Request.load(self.path)

    def test_box_units_com_volume_and_inverse_transform(self):
        request = Request.load(self.path)
        vertices, faces, report = inspect(request)
        self.assertTrue(report['basic_solid_checks_passed'])
        np.testing.assert_allclose(report['dimensions_m'], [.1, .06, .08], atol=1e-15)
        self.assertAlmostEqual(report['physical_volume_m3'], .1 * .06 * .08, places=15)
        np.testing.assert_allclose(report['source_com_in_scaled_y_up_m'], [.12, -.035, .02])
        body = trimesh.Trimesh(vertices, faces, process=False)
        np.testing.assert_allclose(body.center_mass, 0, atol=1e-15)
        source, _ = load_obj(request.source)
        homogeneous = np.column_stack((vertices, np.ones(len(vertices))))
        restored = homogeneous @ np.asarray(report['inspection_to_source_transform']).T
        np.testing.assert_allclose(restored[:, :3], source, atol=1e-12)

    def test_rotation_and_uniform_scale(self):
        rotation = [[1, 0, 0], [0, 0, 1], [0, -1, 0]]
        _, _, original = inspect(Request.load(self.path))
        _, _, rotated = inspect(self.request(source_to_y_up_rotation=rotation))
        np.testing.assert_allclose(rotated['dimensions_m'], [.1, .08, .06])
        _, _, scaled = inspect(self.request(source_unit_m=.002))
        self.assertAlmostEqual(scaled['physical_volume_m3'] / original['physical_volume_m3'], 8)
        np.testing.assert_allclose(scaled['mass_properties']['inertia_reference_kg_m2'],
                                   32 * np.asarray(rotated['mass_properties']['inertia_reference_kg_m2']),
                                   rtol=1e-12, atol=1e-21)

    def test_mass_properties_use_physical_com_and_ignore_sampling_settings(self):
        request = Request.load(self.path)
        _, _, before = inspect(request)
        vertices, faces = load_obj(request.source)
        write_obj(request.source, vertices + [10000, -20000, 30000], faces)
        _, _, translated = inspect(self.request(target_spacing_m=.01, inward_offset_m=.003))
        np.testing.assert_allclose(before['mass_properties']['inertia_reference_kg_m2'],
                                   translated['mass_properties']['inertia_reference_kg_m2'],
                                   rtol=1e-11, atol=1e-21)
        np.testing.assert_allclose(translated['mass_properties']['center_of_mass_m'], 0, atol=1e-14)
        self.assertEqual(translated['physical_volume_m3'], translated['mass_properties']['volume_m3'])

    def test_bad_mass_properties_make_inspection_diagnostic_only(self):
        with patch('mesh_sampling.mesh_io.compute_mass_properties', side_effect=ValueError('Bad inertia')):
            _, _, report = inspect(Request.load(self.path))
        self.assertFalse(report['solid_checks_passed'])
        self.assertIsNone(report['physical_volume_m3'])
        self.assertIsNone(report['mass_properties'])
        self.assertIsNone(report['source_com_in_scaled_y_up_m'])
        self.assertEqual(report['frame'], 'scaled_y_up_uncentered')
        self.assertIn('Bad inertia', report['issues'])

    def test_sphere_approximation_and_rotation(self):
        request = Request.load(self.root / 'sources/sphere/request.json')
        _, _, report = inspect(request)
        exact = 4 / 3 * np.pi * .05**3
        self.assertTrue(report['basic_solid_checks_passed'])
        self.assertLess(abs(report['physical_volume_m3'] / exact - 1), .04)
        np.testing.assert_allclose(report['dimensions_m'], [.1, .1, .1])
        np.testing.assert_allclose(report['source_com_in_scaled_y_up_m'], [.12, .02, .035])

    def test_open_reversed_and_disconnected_solids_are_not_centered(self):
        mesh = trimesh.creation.box()
        variants = [(mesh.vertices, mesh.faces[:-1]),
                    (mesh.vertices, mesh.faces[:, ::-1]),
                    (np.vstack((mesh.vertices, mesh.vertices + [3, 0, 0])),
                     np.vstack((mesh.faces, mesh.faces + len(mesh.vertices))))]
        for vertices, faces in variants:
            with self.subTest(faces=len(faces)):
                write_obj(self.path.parent / 'box.obj', vertices, faces)
                _, _, report = inspect(Request.load(self.path))
                self.assertFalse(report['basic_solid_checks_passed'])
                self.assertIsNone(report['physical_volume_m3'])
                self.assertIsNone(report['mass_properties'])
                self.assertIsNone(report['source_com_in_scaled_y_up_m'])
                self.assertEqual(report['frame'], 'scaled_y_up_uncentered')

    def test_winding_duplicate_and_degenerate_faces(self):
        mesh = trimesh.creation.box()
        reversed_face = mesh.faces.copy()
        reversed_face[0] = reversed_face[0, ::-1]
        for faces, issue in [(reversed_face, 'inconsistent_winding_edges'),
                             (np.vstack((mesh.faces, mesh.faces[:1])), 'duplicate_triangles'),
                             (np.vstack((mesh.faces, [[0, 0, 1]])), 'degenerate_triangles')]:
            write_obj(self.path.parent / 'box.obj', mesh.vertices, faces)
            report = inspect(Request.load(self.path))[2]
            self.assertGreater(report['checks'][issue], 0)

    def test_invalid_requests(self):
        original = self.path.read_text()
        for change in ({'source_unit_m': 0}, {'seed': True}, {'seed': -1},
                       {'target_spacing_m': '0.01'}, {'inward_offset_m': float('nan')},
                       {'unknown': 1}, {'request_version': True},
                       {'source_to_y_up_rotation': [[-1,0,0],[0,1,0],[0,0,1]]},
                       {'source_to_y_up_rotation': [[1,0,0]]}):
            self.path.write_text(original)
            with self.subTest(change=change), self.assertRaises(ValueError):
                self.request(**change)
        self.path.write_text('{"seed": 1, "seed": 2}')
        with self.assertRaisesRegex(ValueError, 'Duplicate'):
            Request.load(self.path)

    def test_bad_obj_and_relative_indices(self):
        path = self.path.parent / 'bad.obj'
        for text in ('', 'v nan 0 0\nf 1 1 1',
                     'v 0 0 0\nf 0 1 1', 'v 0 0 0\nf 1 1 2',
                     'v 0 0 0\nf 1 1 1 1'):
            path.write_text(text)
            with self.subTest(text=text), self.assertRaises(ValueError):
                load_obj(path)
        path.write_text('v 0 0 0\nv 1 0 0\nv 0 1 0\nf -3/1 -2/2 -1/3\n')
        vertices, faces = load_obj(path)
        np.testing.assert_array_equal(faces, [[0, 1, 2]])
        self.assertEqual(vertices.shape, (3, 3))

    def test_cache_reuse_invalidation_and_corruption(self):
        request = Request.load(self.path)
        before = request.source.read_bytes()
        first = inspection_asset(request, self.root / 'cache')
        self.assertFalse(first[-1])
        with patch('mesh_sampling.asset_io.inspect', side_effect=AssertionError('recomputed')):
            second = inspection_asset(request, self.root / 'cache')
        self.assertTrue(second[-1])
        np.testing.assert_array_equal(first[0], second[0])
        changed = inspection_asset(self.request(seed=1), self.root / 'cache')
        self.assertNotEqual(first[-2], changed[-2])
        self.assertEqual(before, request.source.read_bytes())
        (first[-2] / 'physical_mesh.obj').write_text('corrupted')
        with self.assertRaisesRegex(ValueError, 'modified'):
            inspection_asset(request, self.root / 'cache')


if __name__ == '__main__':
    unittest.main()
