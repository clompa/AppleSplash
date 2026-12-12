"""Known insets, approximation error, failure handling, and unchanged body frames."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
import trimesh
from mesh_sampling.asset_io import inset_asset
from mesh_sampling.config import Request
from mesh_sampling.fixtures import generate
from mesh_sampling.mesh_io import inspect, write_obj
from mesh_sampling.offset import create_inset


class OffsetTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        generate(self.root / 'sources')

    def request(self, name='box', resolution=48, tolerance=.001, **changes):
        path = self.root / 'sources' / name / 'inset_request.json'
        data = json.loads(path.read_text())
        data.update(changes)
        data['offset'].update(grid_resolution=resolution, error_tolerance_m=tolerance, probe_count=128)
        path.write_text(json.dumps(data))
        return Request.load(path)

    def build(self, request):
        vertices, faces, inspection = inspect(request)
        before = vertices.copy()
        result = create_inset(vertices, faces, inspection, request)
        np.testing.assert_array_equal(vertices, before)
        return vertices, faces, result

    def test_box_inset_bounds_and_volume_without_recentering(self):
        vertices, faces, (inner, triangles, _, report) = self.build(self.request())
        self.assertTrue(report['inset_checks_passed'], report['issues'])
        np.testing.assert_allclose(inner.min(axis=0), vertices.min(axis=0) + .002, atol=1e-12)
        np.testing.assert_allclose(inner.max(axis=0), vertices.max(axis=0) - .002, atol=1e-12)
        exact = (.1-.004) * (.06-.004) * (.08-.004)
        self.assertLess(abs(report['enclosed_inset_volume_m3'] / exact - 1), .005)
        self.assertEqual(report['frame'], 'physical_body_com')
        self.assertGreater(report['cleanup']['removed_degenerate_triangles'], 0)

    def test_sphere_radius_and_error_improve_with_resolution(self):
        _, _, (coarse, _, _, a) = self.build(self.request('sphere', 24))
        _, _, (fine, _, _, b) = self.build(self.request('sphere', 48))
        # The physical sphere is itself a faceted approximation; allow its chord error.
        self.assertTrue(b['inset_checks_passed'], b['issues'])
        self.assertLess(np.abs(np.linalg.norm(fine, axis=1) - .048).max(), .0011)
        error = lambda report: report['accuracy']['all_queries']['absolute_error_max_m']
        self.assertLess(error(b), error(a))

    def test_fine_box_cleanup_keeps_surface_closed(self):
        # At 128 the extractor emits 1e-13 m sliver edges. Removing their faces
        # without merging endpoints first opens hundreds of boundary edges.
        _, _, (_, _, _, report) = self.build(self.request(resolution=128, tolerance=.0005))
        self.assertTrue(report['inset_checks_passed'], report['issues'])
        self.assertEqual(report['checks']['boundary_edges'], 0)
        self.assertLess(report['cleanup']['max_merge_displacement_m'], 1e-10)

    def test_coarse_error_fails_explicit_tolerance(self):
        _, _, (_, _, _, coarse) = self.build(self.request(resolution=24))
        _, _, (_, _, _, fine) = self.build(self.request(resolution=48))
        self.assertFalse(coarse['inset_checks_passed'])
        self.assertTrue(any('exceeds tolerance' in issue for issue in coarse['issues']))
        self.assertTrue(fine['inset_checks_passed'])

    def test_concave_inset_keeps_physical_com_frame(self):
        vertices, faces, (inner, triangles, _, report) = self.build(self.request('concave_prism', 64))
        self.assertTrue(report['inset_checks_passed'], report['issues'])
        # An asymmetric concave shape's inset COM need not equal the physical COM.
        com = trimesh.Trimesh(inner, triangles, process=False).center_mass
        self.assertGreater(np.linalg.norm(com), 1e-5)
        self.assertEqual(report['topology']['physical_euler'], report['topology']['inset_euler'])

    def test_excessive_offset_and_invalid_source_fail(self):
        _, _, (vertices, faces, _, report) = self.build(self.request('thin_box'))
        self.assertFalse(report['inset_checks_passed'])
        self.assertEqual(len(faces), 0)
        self.assertTrue(any('thickness limit' in issue for issue in report['issues']))
        with self.assertRaisesRegex(ValueError, 'physical mesh'):
            self.build(self.request('open_box'))

    def test_neck_loss_is_rejected_as_topology_change(self):
        mesh = trimesh.creation.revolve(np.array([[0,-.05], [.02,-.05], [.02,-.01],
                [.003,-.01], [.003,.01], [.02,.01], [.02,.05], [0,.05]]), sections=16)
        path = self.root / 'sources/box/box.obj'
        write_obj(path, mesh.vertices, mesh.faces)
        request = self.request(resolution=48, inward_offset_m=.004, source_unit_m=1.)
        _, _, (_, _, _, report) = self.build(request)
        self.assertFalse(report['inset_checks_passed'])
        self.assertGreater(report['checks']['edge_connected_components'], 1)
        request.settings['offset']['allow_topology_change'] = True
        _, _, (_, _, _, allowed) = self.build(request)
        self.assertFalse(allowed['inset_checks_passed'])
        self.assertTrue(any('edge-connected' in issue for issue in allowed['issues']))

    def test_thin_loop_loss_requires_opt_in_and_keeps_accuracy_checks(self):
        # A torus with a varying tube radius loses its thin section under erosion,
        # leaving one closed C-shaped solid. This is a real genus change, not a mock.
        n, m = 48, 16
        u, v = np.meshgrid(np.arange(n) * 2*np.pi/n, np.arange(m) * 2*np.pi/m,
                           indexing='ij')
        radius = .006 + .004*np.cos(u)
        vertices = np.stack(((.03 + radius*np.cos(v))*np.cos(u), radius*np.sin(v),
                             (.03 + radius*np.cos(v))*np.sin(u)), axis=-1).reshape(-1, 3)
        faces = []
        for i in range(n):
            for j in range(m):
                a, b = i*m+j, ((i+1) % n)*m+j
                c, d = ((i+1) % n)*m+(j+1) % m, i*m+(j+1) % m
                faces.extend(((a, b, c), (a, c, d)))
        mesh = trimesh.Trimesh(vertices, faces, process=False)
        if mesh.volume < 0:
            mesh.invert()
        write_obj(self.root / 'sources/box/box.obj', mesh.vertices, mesh.faces)
        request = self.request(resolution=64, inward_offset_m=.004, source_unit_m=1.)
        _, _, (_, _, _, strict) = self.build(request)
        self.assertFalse(strict['inset_checks_passed'])
        self.assertEqual(strict['topology']['physical_euler'], 0)
        self.assertEqual(strict['topology']['inset_euler'], 2)
        self.assertEqual(strict['issues'],
                         ['Inset changes surface topology (Euler characteristic differs)'])
        request.settings['offset']['allow_topology_change'] = True
        _, _, (_, _, _, allowed) = self.build(request)
        self.assertTrue(allowed['inset_checks_passed'], allowed['issues'])
        self.assertTrue(allowed['topology']['changed'])
        self.assertEqual(len(allowed['warnings']), 1)
        self.assertEqual(allowed['accuracy']['all_queries']['not_strictly_inside_count'], 0)
        request.settings['offset']['error_tolerance_m'] = .0001
        _, _, (_, _, _, inaccurate) = self.build(request)
        self.assertFalse(inaccurate['inset_checks_passed'])
        self.assertTrue(any('exceeds tolerance' in issue for issue in inaccurate['issues']))

    def test_inset_cache_reuses_and_preserves_failed_status(self):
        request = self.request()
        original = request.source.read_bytes()
        result = inset_asset(request, self.root / 'cache/inset')
        with patch('mesh_sampling.offset.create_inset', side_effect=AssertionError('recomputed')):
            reused = inset_asset(request, self.root / 'cache/inset')
        self.assertTrue(reused.reused)
        np.testing.assert_array_equal(result.vertices, reused.vertices)
        self.assertEqual(original, request.source.read_bytes())
        changed = inset_asset(self.request(resolution=24), self.root / 'cache/inset')
        self.assertNotEqual(result.directory, changed.directory)
        self.assertFalse(changed.report['inset_checks_passed'])
        failed = inset_asset(self.request(resolution=24), self.root / 'cache/inset')
        self.assertTrue(failed.reused)
        self.assertFalse(failed.report['inset_checks_passed'])
        (result.directory / 'inset_mesh.obj').write_text('changed')
        with self.assertRaisesRegex(ValueError, 'modified'):
            inset_asset(request, self.root / 'cache/inset')

    def test_offset_settings_are_explicit_and_validated(self):
        path = self.root / 'sources/box/inset_request.json'
        original = path.read_text()
        for block in ({'grid_resolution': True, 'error_tolerance_m': .001},
                      {'grid_resolution': 4, 'error_tolerance_m': .001},
                      {'grid_resolution': 200, 'error_tolerance_m': .001},
                      {'grid_resolution': 32, 'error_tolerance_m': .002},
                      {'grid_resolution': 32, 'error_tolerance_m': .001, 'probe_count': 0},
                      {'grid_resolution': 32, 'error_tolerance_m': .001, 'allow_topology_change': 1},
                      {'grid_resolution': 32, 'error_tolerance_m': .001, 'allow_topology_change': 'true'},
                      {'grid_resolution': 32, 'error_tolerance_m': .001, 'unknown': 1}):
            data = json.loads(original)
            data['offset'] = block
            path.write_text(json.dumps(data))
            with self.assertRaises(ValueError):
                Request.load(path)
        no_settings = Request.load(self.root / 'sources/box/request.json')
        with self.assertRaisesRegex(ValueError, 'explicit offset'):
            inset_asset(no_settings, self.root / 'cache/inset')


if __name__ == '__main__':
    unittest.main()
