"""Campaign integrity and fail-closed checks; never launch a training simulation."""
import copy
import json
import tempfile
import unittest
from pathlib import Path

from prepare_training_suite import DEFAULT_SUITE, ROOT, digest
from training_batch import checked_water, preflight, select, validate_run


class TrainingSuite(unittest.TestCase):
    def setUp(self):
        self.manifest = json.loads((DEFAULT_SUITE / 'manifest.json').read_text())

    def test_all_configs_match_manifest_and_share_water_by_resolution(self):
        groups = {}
        for row in self.manifest['rows']:
            path = DEFAULT_SUITE / row['config']
            self.assertEqual(digest(path), row['sha256'])
            cfg = json.loads(path.read_text())
            self.assertEqual(cfg['scene']['water_state'],
                             self.manifest['water_states'][row['resolution']]['file'])
            self.assertEqual(cfg['time']['duration'], 8.0)
            self.assertFalse(cfg['time']['adaptive'])
            self.assertEqual(cfg['time']['initial_dt'], .0005)
            self.assertEqual(cfg['output']['frame_interval'], .02)
            groups.setdefault(row['group'], []).append(row)
        for rows in groups.values():
            self.assertEqual(len({r['split'] for r in rows}), 1)
            if rows[0]['split'] == 'test':
                self.assertEqual({r['resolution'] for r in rows}, {'train', 'coarse', 'fine'})
                self.assertEqual(len({(r['x'], r['z'], r['gap']) for r in rows}), 1)

    def test_stages_are_small_by_default_and_test_releases_stay_held_out(self):
        expected = {'first': 1, 'starter': 8, 'calibration': 6, 'train': 96,
                    'validation': 16, 'test': 16, 'prepare': 2, 'resolution': 32}
        for stage, count in expected.items():
            self.assertEqual(len(select(self.manifest, stage)), count)
        self.assertEqual(select(self.manifest, 'first')[0], select(self.manifest, 'train')[0])
        self.assertTrue(all(r['split'] == 'test' for r in select(self.manifest, 'resolution')))

    def test_water_cannot_silently_change_or_be_missing(self):
        with tempfile.TemporaryDirectory() as td:
            suite = Path(td)
            state = suite / 'water.json'
            state.write_text(json.dumps({'schema_version': 1, 'dimension': 3,
                                        'particles': [{'id': 0, 'position': [0, 0, 0],
                                                       'velocity': [0, 0, 0]}]}))
            checksum = digest(state)
            state.with_suffix('.sha256').write_text(checksum)
            entry = {'file': state.name, 'sha256': checksum}
            self.assertEqual(checked_water(suite, entry)[1], checksum)
            state.write_text(state.read_text() + ' ')
            with self.assertRaisesRegex(ValueError, 'checksum'):
                checked_water(suite, entry)
            state.unlink()
            with self.assertRaisesRegex(ValueError, 'Missing'):
                checked_water(suite, entry)

    def test_preflight_catches_teacher_changes_and_missing_resolution_state(self):
        manifest = copy.deepcopy(self.manifest)
        manifest['teacher_source_sha256']['src/output.cpp'] = 'changed'
        with self.assertRaisesRegex(ValueError, 'Teacher changed'):
            preflight(DEFAULT_SUITE, manifest, select(manifest, 'first'))
        with tempfile.TemporaryDirectory() as td:
            suite = Path(td)
            row = copy.deepcopy(select(self.manifest, 'resolution')[0])
            cfg = json.loads((DEFAULT_SUITE / row['config']).read_text())
            cfg['scene']['objects'][0]['asset'] = str(ROOT / 'assets/runtime/sphere/metadata.json')
            path = suite / row['config']
            path.write_text(json.dumps(cfg))
            row['sha256'] = digest(path)
            with self.assertRaisesRegex(ValueError, 'Missing'):
                preflight(suite, self.manifest, [row])

    def test_resume_rejects_failed_run_and_changed_water(self):
        with tempfile.TemporaryDirectory() as td:
            run = Path(td)
            (run / 'status.json').write_text(json.dumps({'state': 'failed'}))
            row = select(self.manifest, 'first')[0]
            with self.assertRaisesRegex(ValueError, 'incomplete/failed'):
                validate_run(run, row)
            (run / 'status.json').write_text(json.dumps({'state': 'completed'}))
            (run / 'provenance.json').write_text(json.dumps({'initial_water_state_sha256': 'other'}))
            with self.assertRaisesRegex(ValueError, 'different water'):
                validate_run(run, row, 'expected')


if __name__ == '__main__':
    unittest.main()
