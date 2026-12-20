"""Verify the small design and stage boundaries without running fluid simulations."""
import json
import tempfile
import unittest
from pathlib import Path

from generate_dataset import generate
from training_batch import select
from prepare_minimal_suite import MINIMAL_SUITE
from prepare_training_suite import digest


class MinimalSuite(unittest.TestCase):
    def test_written_campaign_has_the_selected_contract(self):
        manifest = json.loads((MINIMAL_SUITE / 'manifest.json').read_text())
        self.assertEqual(manifest['fixed_dt'], .000625)
        self.assertEqual(len(select(manifest, 'calibration')), 2)
        self.assertEqual(len(select(manifest, 'dataset')), 18)
        self.assertEqual(len(select(manifest, 'resolution')), 4)
        for row in manifest['rows']:
            path = MINIMAL_SUITE / row['config']
            self.assertEqual(digest(path), row['sha256'])
            cfg = json.loads(path.read_text())
            self.assertEqual(cfg['time']['duration'], 4)
            self.assertEqual(cfg['time']['initial_dt'], .000625)
            self.assertEqual(cfg['scene']['water_state'],
                             manifest['water_states'][row['resolution']]['file'])

    def test_small_design_covers_range_and_has_only_two_resolution_groups(self):
        with tempfile.TemporaryDirectory() as td:
            destination = Path(td) / 'suite'
            manifest = generate(destination, 'production', duration=4, dt=.001,
                                campaign='small_test',
                                split_counts=[('train', 12), ('validation', 3), ('test', 3)],
                                resolution_test_count=2)
            self.assertEqual(len(select(manifest, 'dataset')), 18)
            self.assertEqual(len(select(manifest, 'resolution')), 4)
            self.assertEqual(len(select(manifest, 'first')), 1)
            self.assertEqual(len(select(manifest, 'train')), 12)
            for axis, low, high in [('x', .10, .22), ('z', .10, .22), ('gap', .02, .10)]:
                bins = {int(12 * (r[axis] - low) / (high - low))
                        for r in select(manifest, 'train')}
                self.assertEqual(bins, set(range(12)))
            for row in manifest['rows']:
                cfg = json.loads((destination / row['config']).read_text())
                self.assertEqual(cfg['time']['duration'], 4)
                self.assertEqual(cfg['time']['initial_dt'], .001)
                self.assertEqual(cfg['time']['max_dt'], .001)
                self.assertFalse(cfg['time']['adaptive'])

    def test_misaligned_fixed_step_is_rejected_before_any_output(self):
        with tempfile.TemporaryDirectory() as td:
            destination = Path(td) / 'suite'
            with self.assertRaises(ValueError):
                generate(destination, 'production', dt=.003)
            self.assertFalse(destination.exists())


if __name__ == '__main__':
    unittest.main()
