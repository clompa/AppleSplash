"""Sampling quality, repeatable generation, hole detection, and asset round trips."""
import ctypes
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from mesh_sampling.asset_io import inset_asset, sample_asset
from mesh_sampling.config import Request
from mesh_sampling.fixtures import generate
from mesh_sampling.sampling import blue_noise, create_samples, measure_samples


class SamplingTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        generate(self.root / 'sources')
        self.path = self.root / 'sources/box/sampling_request.json'
        data = json.loads(self.path.read_text())
        data['target_spacing_m'] = .01
        data['offset'].update(grid_resolution=48, probe_count=128)
        data['sampling'].update(coverage_tolerance_m=.0125, probe_count=128)
        self.path.write_text(json.dumps(data))
        self.request = Request.load(self.path)
        self.inset = inset_asset(self.request, self.root / 'prepared/inset')

    def test_spacing_coverage_and_barycentric_membership(self):
        arrays, report = create_samples(self.inset, self.request)
        self.assertTrue(report['sampling_checks_passed'], report['issues'])
        quality = report['measurements']
        self.assertGreaterEqual(quality['nearest_neighbor']['min_m'], .01 - 1e-10)
        self.assertLessEqual(quality['coverage']['max_m'], .0125)
        self.assertEqual(quality['not_strictly_inside_count'], 0)
        triangles = self.inset.vertices[self.inset.faces[arrays['face_ids']]]
        reconstructed = np.einsum('ij,ijk->ik', arrays['barycentric'], triangles)
        np.testing.assert_allclose(reconstructed, arrays['positions'], atol=1e-14)
        np.testing.assert_allclose(arrays['barycentric'].sum(axis=1), 1, atol=1e-14)

    def test_fresh_workers_reproduce_points_and_seed_changes_them(self):
        first = blue_noise(self.inset.vertices, self.inset.faces, .01, 37)
        second = blue_noise(self.inset.vertices, self.inset.faces, .01, 37)
        for key in first:
            np.testing.assert_array_equal(first[key], second[key])
        changed = blue_noise(self.inset.vertices, self.inset.faces, .01, 38)
        self.assertFalse(np.array_equal(first['positions'], changed['positions']))

    def test_worker_does_not_change_parent_c_random_state(self):
        runtime = ctypes.CDLL(None)
        runtime.srand.argtypes = [ctypes.c_uint]
        runtime.rand.restype = ctypes.c_int
        runtime.srand(123)
        expected = runtime.rand()
        runtime.srand(123)
        blue_noise(self.inset.vertices, self.inset.faces, .01, 38)
        self.assertEqual(runtime.rand(), expected)

    def test_full_unsigned_seed_range_is_supported(self):
        data = json.loads(self.path.read_text())
        data['seed'] = 2**32 - 1
        self.path.write_text(json.dumps(data))
        request = Request.load(self.path)
        inset = inset_asset(request, self.root / 'prepared/inset')
        _, report = create_samples(inset, request)
        self.assertTrue(report['sampling_checks_passed'], report['issues'])
        self.assertLessEqual(report['measurements']['probe_seed'], 2**31 - 1)

    def test_missing_patch_fails_coverage_despite_valid_separation(self):
        arrays, report = create_samples(self.inset, self.request)
        kept = arrays['positions'][arrays['positions'][:, 0] < 0]
        measurements, _ = measure_samples(kept, self.inset, self.request)
        self.assertGreaterEqual(measurements['nearest_neighbor']['min_m'], .01 - 1e-10)
        self.assertGreater(measurements['coverage']['max_m'], .0125)
        self.assertTrue(any('coverage' in issue for issue in measurements['issues']))

    def test_asset_roundtrip_reuse_and_csv_integrity(self):
        result = sample_asset(self.request, self.root / 'prepared/samples')
        with patch('mesh_sampling.sampling.create_samples', side_effect=AssertionError('recomputed')):
            reused = sample_asset(self.request, self.root / 'prepared/samples')
        self.assertTrue(reused.reused)
        np.testing.assert_array_equal(result.arrays['positions'], reused.arrays['positions'])
        expected = result.inset.inspection['mass_properties']
        metadata = json.loads((result.directory / 'metadata.json').read_text())
        inset_metadata = json.loads((result.inset.directory / 'metadata.json').read_text())
        inspection_id = inset_metadata['physical_preparation_id']
        inspection_metadata = json.loads(
            (self.root / 'prepared/inspection' / inspection_id / 'metadata.json').read_text())
        for stage in (metadata, inset_metadata, inspection_metadata):
            self.assertEqual(stage['inspection']['mass_properties'], expected)
        self.assertEqual(reused.inset.inspection['mass_properties'], expected)
        csv = np.genfromtxt(result.directory / 'samples.csv', names=True, delimiter=',')
        np.testing.assert_array_equal(csv['sample_id'], np.arange(len(csv)))
        np.testing.assert_array_equal(np.column_stack([csv[k] for k in ('x_m','y_m','z_m')]),
                                      result.arrays['positions'])
        (result.directory / 'samples.csv').write_text('modified')
        with self.assertRaisesRegex(ValueError, 'modified'):
            sample_asset(self.request, self.root / 'prepared/samples')

    def test_failed_quality_is_saved_and_never_becomes_successful_on_reuse(self):
        data = json.loads(self.path.read_text())
        data['sampling']['coverage_tolerance_m'] = 1e-6
        self.path.write_text(json.dumps(data))
        request = Request.load(self.path)
        first = sample_asset(request, self.root / 'prepared/samples')
        second = sample_asset(request, self.root / 'prepared/samples')
        self.assertFalse(first.report['sampling_checks_passed'])
        self.assertTrue(second.reused)
        self.assertEqual(first.report, second.report)
        self.assertEqual(second.report['status'], 'failed')

    def test_rejects_failed_inset_and_unreasonable_sampling_allocations(self):
        self.inset.report['inset_checks_passed'] = False
        with self.assertRaisesRegex(ValueError, 'accepted inset'):
            create_samples(self.inset, self.request)
        for spacing in (0, -1, float('nan'), 1e-300, 1e4):
            with self.subTest(spacing=spacing), self.assertRaises(ValueError):
                blue_noise(self.inset.vertices, self.inset.faces, spacing, 0)

    def test_invalid_or_missing_sampling_settings(self):
        original = json.loads(self.path.read_text())
        for block in ({}, {'coverage_tolerance_m': -1}, {'coverage_tolerance_m': True},
                      {'coverage_tolerance_m': .01, 'probe_count': 0},
                      {'coverage_tolerance_m': .01, 'unknown': 1}):
            original['sampling'] = block
            self.path.write_text(json.dumps(original))
            with self.assertRaises(ValueError):
                Request.load(self.path)
        request = Request.load(self.root / 'sources/box/inset_request.json')
        with self.assertRaisesRegex(ValueError, 'explicit sampling'):
            sample_asset(request, self.root / 'prepared/samples')


if __name__ == '__main__':
    unittest.main()
