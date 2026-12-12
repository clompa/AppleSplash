"""Acceptance cases distinguishing closed topology from a usable solid surface."""
from pathlib import Path
import tempfile
import unittest
import numpy as np
import trimesh
from mesh_sampling.asset_io import inspection_asset
from mesh_sampling.config import Request
from mesh_sampling.fixtures import generate, validation_examples
from mesh_sampling.validation import solid_checks


class SolidValidationTests(unittest.TestCase):
    def check_pairs(self, vertices, faces, expected):
        checks, _ = solid_checks(np.asarray(vertices, dtype=float), np.asarray(faces, dtype=np.int64))
        self.assertTrue(checks['self_intersections_checked'])
        self.assertEqual(checks['self_intersecting_face_pairs'], expected)

    def test_normal_shared_edges_and_vertex_fans_are_allowed(self):
        # Ordinary cube triangulation and curved vertex fans are not intersections.
        for mesh in (trimesh.creation.box(), trimesh.creation.icosphere(subdivisions=2)):
            checks, issues = solid_checks(mesh.vertices, mesh.faces)
            self.assertEqual(issues, [])
            self.assertTrue(checks['vertex_manifoldness_checked'])
            self.assertEqual(checks['self_intersection_pair_count'], 0)

    def test_crossing_and_coplanar_nonadjacent_triangles(self):
        faces = [[0, 1, 2], [3, 4, 5]]
        crossing = [[-1,-1,0], [1,-1,0], [0,1,0], [0,-.5,-1], [0,-.5,1], [0,.5,0]]
        overlap = [[0,0,0], [2,0,0], [0,2,0], [.2,.2,0], [1,.2,0], [.2,1,0]]
        self.check_pairs(crossing, faces, [[0, 1]])
        self.check_pairs(overlap, faces, [[0, 1]])

    def test_shared_edge_and_shared_vertex_do_not_hide_overlap(self):
        # These pairs share legal topology but overlap elsewhere in the same plane.
        self.check_pairs([[0,0,0], [2,0,0], [0,2,0], [1,1,0]],
                         [[0,1,2], [1,0,3]], [[0, 1]])
        self.check_pairs([[0,0,0], [2,0,0], [0,2,0], [1,0,0], [0,1,0]],
                         [[0,1,2], [0,3,4]], [[0, 1]])

    def test_touching_without_shared_indices_is_rejected_but_a_gap_is_allowed(self):
        vertices = np.array([[0,0,0], [1,0,0], [0,1,0], [0,0,0], [-1,0,0], [0,-1,0]], float)
        self.check_pairs(vertices, [[0,1,2], [3,4,5]], [[0, 1]])
        vertices[3:, 2] = 1e-7
        self.check_pairs(vertices, [[0,1,2], [3,4,5]], [])

    def test_pinched_vertex_passes_edges_but_fails_link(self):
        mesh = validation_examples()['pinched_sphere']
        checks, issues = solid_checks(mesh.vertices, mesh.faces)
        self.assertTrue(checks['basic_topology_checks_passed'])
        self.assertEqual(checks['edge_connected_components'], 1)
        self.assertEqual(checks['nonmanifold_vertices'], 1)
        self.assertTrue(any('one fan' in issue for issue in issues))

    def test_closed_crossed_sphere_passes_edges_but_fails_intersections(self):
        mesh = validation_examples()['crossed_sphere']
        before = mesh.vertices.copy()
        for scale in (1e-6, 1, 1e6):
            checks, issues = solid_checks(mesh.vertices * scale, mesh.faces)
            self.assertTrue(checks['basic_topology_checks_passed'])
            self.assertGreater(checks['self_intersection_pair_count'], 0)
            self.assertTrue(issues)
        np.testing.assert_array_equal(mesh.vertices, before)

    def test_invalid_geometry_never_gets_physical_properties_even_from_cache(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            generate(root / 'sources')
            for name in ('open_box', 'crossed_sphere', 'pinched_sphere'):
                request = Request.load(root / 'sources' / name / 'request.json')
                first = inspection_asset(request, root / 'cache')
                second = inspection_asset(request, root / 'cache')
                report = second[2]
                self.assertTrue(second[-1])
                self.assertEqual(first[2], report)
                self.assertFalse(report['solid_checks_passed'])
                self.assertIsNone(report['physical_volume_m3'])
                self.assertIsNone(report['source_com_in_scaled_y_up_m'])

    def test_degenerate_faces_skip_backend_without_passing_validation(self):
        mesh = trimesh.creation.box()
        faces = np.vstack((mesh.faces, [[0, 0, 1]]))
        checks, issues = solid_checks(mesh.vertices, faces)
        self.assertFalse(checks['self_intersections_checked'])
        self.assertIsNone(checks['self_intersection_pair_count'])
        self.assertIn('self_intersection_skip_reason', checks)
        self.assertTrue(issues)


if __name__ == '__main__':
    unittest.main()
