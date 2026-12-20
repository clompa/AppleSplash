"""Focused conversion/CLI-boundary checks. Run: python -m unittest discover -s tests -p test_rendering.py"""
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from rendering.extrusion import extrude
from rendering.reconstruction import ReconstructionSettings, reconstruct
from rendering.rendering_pipeline import read_frame, select_sequence_frames, reconstruct_sequence
from rendering.mesh_viewer import frame_at_time, load_sequence

SETTINGS = ReconstructionSettings(.0125, .05, .00625)


class RenderingTests(unittest.TestCase):
    def test_cell_centres_preserve_xy_and_report_rounded_depth(self):
        xy = np.array([[1., 2.], [3., 4.]])
        e = extrude(xy, layer_spacing_m=.025, depth_m=.061)
        self.assertEqual(e.layer_count, 3)
        self.assertAlmostEqual(e.actual_depth_m, .075)
        np.testing.assert_array_equal(e.positions[:, :2], np.tile(xy, (3, 1)))
        np.testing.assert_allclose(e.positions[:, 2], np.repeat([-.025, 0, .025], 2), atol=1e-15)
        np.testing.assert_array_equal(xy, [[1, 2], [3, 4]])
        self.assertEqual(extrude(xy, layer_spacing_m=.025, depth_m=.2).layer_count, 8)

    def test_bad_geometry_and_lengths(self):
        for points in ([], [[1, 2, 3]], [[np.nan, 2]], [[np.inf, 2]]):
            with self.subTest(points=points), self.assertRaises(ValueError):
                extrude(points, layer_spacing_m=.025, depth_m=.2)
        for spacing, depth in ((0, .2), (.025, -1), (np.nan, .2), (.025, np.inf)):
            with self.assertRaises(ValueError):
                extrude([[0, 0]], layer_spacing_m=spacing, depth_m=depth)

    def test_invalid_3d_and_settings_do_not_create_output(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)/'out'
            for points in ([], [[1, 2]], [[1, 2, np.nan]]):
                with self.assertRaises(ValueError):
                    reconstruct(points, SETTINGS, out)
            with self.assertRaises(ValueError):
                reconstruct([[0, 0, 0]], ReconstructionSettings(0, .05, .01), out)
            self.assertFalse(out.exists())

    def test_failed_cli_is_logged_and_existing_output_protected(self):
        version = subprocess.CompletedProcess([], 0, stdout='splashsurf test')
        failure = subprocess.CompletedProcess([], 7)
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp)/'out'
            with patch('rendering.reconstruction.executable_path', return_value='/fake'), \
                 patch('rendering.reconstruction.subprocess.run', side_effect=[version, failure]) as run:
                with self.assertRaisesRegex(RuntimeError, 'exited 7'):
                    reconstruct([[0, 0, 0]], SETTINGS, out)
                command = run.call_args_list[1].args[0]
                self.assertEqual(command[command.index('--smoothing-length')+1], '4.0')
                self.assertEqual(command[command.index('--cube-size')+1], '0.5')
            self.assertEqual(json.loads((out/'reconstruction.json').read_text())['status'], 'failed')
            before = {p.name:p.read_bytes() for p in out.iterdir()}
            with patch('rendering.reconstruction.executable_path', return_value='/fake'), \
                 patch('rendering.reconstruction.subprocess.run', return_value=version):
                with self.assertRaises(FileExistsError):
                    reconstruct([[0, 0, 0]], SETTINGS, out)
            self.assertEqual(before, {p.name:p.read_bytes() for p in out.iterdir()})

    def test_time_selection_dimension_and_path_checks(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root/'frames.csv').write_text('time,file\n0,a.csv\n0.2,b.csv\n')
            for name in ('a','b'):
                (root/f'{name}.csv').write_text('id,x,y,z\n0,1,2,3\n1,4,5,6\n')
            positions, path, time = read_frame(root, .19, 'native_3d')
            np.testing.assert_array_equal(positions, [[1,2,3],[4,5,6]])
            self.assertEqual((path.name, time), ('b.csv', .2))
            for t in (-1, 1, np.nan):
                with self.assertRaises(ValueError): read_frame(root, t, 'native_3d')
            with self.assertRaises(ValueError): read_frame(root, 0, 'extruded_2d')
            (root/'a.csv').write_text('id,x,y,z\n1,1,2,3\n')
            # ID zero may have been removed; permanent IDs need not match row indices.
            np.testing.assert_array_equal(read_frame(root, 0, 'native_3d')[0], [[1, 2, 3]])
            (root/'frames.csv').write_text('time,file\n0,../escape.csv\n')
            with self.assertRaises(ValueError): read_frame(root, 0, 'native_3d')


class SequenceTests(unittest.TestCase):
    """Use tiny irregular timestamp fixtures to expose timing and failure mistakes."""

    def test_selection_preserves_actual_times_and_last_sample(self):
        # A stride must retain the final sample even when it misses the stride grid.
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root/'frames.csv').write_text('time,file\n0,a\n0.11,b\n0.23,c\n0.31,d\n')
            self.assertEqual(select_sequence_frames(root, stride=2), [0.,.23,.31])
            self.assertEqual(select_sequence_frames(root, .1, .3), [.11,.23])
            for start,end,stride in [(0,1,1),(.3,.1,1),(0,.3,0),(.12,.2,1)]:
                with self.assertRaises(ValueError): select_sequence_frames(root,start,end,stride)

    def test_playback_holds_irregular_samples_and_includes_endpoint(self):
        # This is physical-time selection, not one frame per display refresh.
        times = [0., .11, .23, .31]
        self.assertEqual([frame_at_time(times,t) for t in [-1,0,.109,.11,.30,.31,1]],
                         [0,0,0,1,2,3,3])

    def test_failure_retains_completed_frames_and_protects_existing_sequence(self):
        # Simulate a later tool failure without invoking Splashsurf in the unit test.
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            records = root/'records'
            records.mkdir()
            (records/'frames.csv').write_text('time,file\n0,a\n0.1,b\n')
            out = root/'sequence'
            result = {'tank':{'min':[0,0],'max':[1,1]}, 'preparation':{'mode':'extruded_2d'},
                      'actual_time_s':0., 'reconstruction':{'mesh':{}}}
            with patch('rendering.rendering_pipeline.reconstruct_frame',
                       side_effect=[result, RuntimeError('tool failed')]):
                with self.assertRaisesRegex(RuntimeError, 'tool failed'):
                    reconstruct_sequence(records,out,{})
            state = json.loads((out/'sequence.json').read_text())
            self.assertEqual(state['status'], 'failed')
            self.assertEqual(len(state['frames']), 1)
            before = (out/'sequence.json').read_bytes()
            with self.assertRaises(FileExistsError): reconstruct_sequence(records,out,{})
            self.assertEqual(before, (out/'sequence.json').read_bytes())
            with self.assertRaises(ValueError): load_sequence(out)

    def test_viewer_checks_index_order_and_paths(self):
        # Moving a sequence is supported; reading outside it is not.
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root/'mesh.obj').touch()
            (root/'particles.vtk').touch()
            frames = [{'time_s':t, 'mesh':'mesh.obj','particles':'particles.vtk'} for t in [0.,.2]]
            index = root/'sequence.json'
            index.write_text(json.dumps({'status':'completed','frames':frames}))
            self.assertEqual(load_sequence(root)[1], [0.,.2])
            frames[1]['time_s'] = 0.
            index.write_text(json.dumps({'status':'completed','frames':frames}))
            with self.assertRaises(ValueError): load_sequence(root)
            frames[1]['time_s'] = .2
            frames[0]['mesh'] = '../missing.obj'
            index.write_text(json.dumps({'status':'completed','frames':frames}))
            with self.assertRaises(ValueError): load_sequence(root)


class AnimationTimingTests(unittest.TestCase):
    """Check movie timing independently of Blender and expensive image rendering."""

    def test_export_resolution_preserves_defaults_and_supports_full_hd(self):
        from rendering.blender_animation import render_dimensions
        self.assertEqual(render_dimensions('720p',75),[960,540])
        self.assertEqual(render_dimensions('1080p',100),[1920,1080])
        self.assertEqual(render_dimensions('1080p',75),[1440,810])
        for resolution, percentage in [('invalid',100),('1080p',0),('720p',101),('720p',True)]:
            with self.assertRaises(ValueError):
                render_dimensions(resolution,percentage)

    def test_roundoff_does_not_repeat_the_previous_fixed_rate_mesh(self):
        from rendering.blender_animation import movie_schedule
        # Recorded CSV times have tiny integration roundoff around the movie grid.
        times = [0.,.02000000000000001,.04000000000000003]
        self.assertEqual([i for _,i in movie_schedule(times,50)], [0,1])

    def test_irregular_recordings_hold_states_at_display_interval_starts(self):
        from rendering.blender_animation import movie_schedule
        schedule = movie_schedule([0.,.03,.075],50)
        self.assertEqual([i for _,i in schedule], [0,0,1,1])
        self.assertEqual(schedule[-1][0], .06)

    def test_three_seconds_encodes_exactly_ninety_frames_at_thirty_fps(self):
        from rendering.blender_animation import movie_schedule
        schedule = movie_schedule([0., 1., 2., 3.],30)
        self.assertEqual(len(schedule),90)
        self.assertEqual(len(schedule)/30,3.)
        self.assertAlmostEqual(schedule[-1][0],89/30)
        for times,fps in [([],50),([0.,0.],50),([0.,float('nan')],50),([0.,1.],0)]:
            with self.assertRaises(ValueError): movie_schedule(times,fps)


if __name__ == '__main__':
    unittest.main()
