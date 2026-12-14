"""Recorded object poses, snapshot integrity and portable native-3D exports."""
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from rendering.rigid_objects import recorded_objects, export_objects, world_meshes, pose_arrays
from rendering.rendering_pipeline import reconstruct_frame, reconstruct_sequence, experiment_preset
from rendering.mesh_viewer import load_sequence, tank_outline


class RecordedObjectTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.records = self.root / 'records'
        asset = self.records / 'assets/sphere'
        asset.mkdir(parents=True)
        self.mesh_text = ('v 0.01 0 0\nv 0 0.02 0\nv 0 0 0.03\nv -0.01 -0.02 -0.03\n'
                          'f 1 3 2\nf 1 2 4\nf 2 3 4\nf 3 1 4\n')
        self.physical = asset / 'physical_mesh.obj'
        self.physical.write_text(self.mesh_text)
        metadata = {'inspection': {'solid_checks_passed': True, 'frame': 'body_com',
                                   'coordinate_units': 'm', 'up_axis': 'y'},
                    'file_sha256': {'physical_mesh.obj': hashlib.sha256(self.physical.read_bytes()).hexdigest()}}
        self.asset_metadata = asset / 'metadata.json'
        self.asset_metadata.write_text(json.dumps(metadata))
        self.config = {'dimension': 3, 'sampling': {'particle_spacing': .01},
                       'kernel': {'support_radius': .02},
                       'scene': {'tank': {'min': [0,0,0], 'max': [.3,.3,.3]},
                                 'objects': [{'id': 'sphere', 'shape': 'mesh', 'motion': 'dynamic',
                                              'asset': 'assets/sphere/metadata.json',
                                              'position': [99,99,99]}]}}
        (self.records / 'config.json').write_text(json.dumps(self.config))
        (self.records / 'summary.json').write_text('{"status":"completed"}')
        (self.records / 'metadata.json').write_text(
            '{"body_frame_pattern":"frames/frame_NNNNNN_bodies.json"}')
        (self.records / 'frames').mkdir()
        self.frame = self.records / 'frames/frame_000000.csv'
        self.frame.write_text('id,x,y,z\n0,0.1,0.1,0.1\n')
        (self.records / 'frames.csv').write_text('time,file\n0,frames/frame_000000.csv\n')
        self.body_path = self.frame.with_name('frame_000000_bodies.json')
        self.body = {'id': 'sphere', 'position': [.12,.13,.12],
                     'orientation': [float(np.cos(np.pi/4)),0,float(np.sin(np.pi/4)),0]}
        self.write_body()
        self.preset = {'mode': 'native_3d', 'reconstruction': {
            'particle_radius_m': .005, 'smoothing_length_m': .01, 'cube_size_m': .0025}}

    def write_body(self, time=0.):
        self.body_path.write_text(json.dumps({'time': time, 'bodies': [self.body]}))

    def objects(self):
        return recorded_objects(self.records, self.frame, 0., self.config)

    def fake_reconstruct(self, positions, settings, out, *, executable=None):
        out.mkdir()
        (out / 'water.obj').write_text(self.mesh_text)
        (out / 'particles.vtk').write_text('POINTS 1 double\n0.1 0.1 0.1\n')
        return {'mesh': {'bounds_m': {'min': [-.01,-.02,-.03], 'max': [.01,.02,.03]},
                         'signed_volume_m3': .000001}}

    def test_recorded_pose_is_used_once_and_source_mesh_is_preserved(self):
        before = self.physical.read_bytes()
        objects, hashes = self.objects()
        destination = self.root / 'export'
        destination.mkdir()
        exported = export_objects(objects, destination)
        name, vertices, faces = world_meshes(destination, exported)[0]
        # 90 degrees about y: local +x becomes world -z.
        np.testing.assert_allclose(vertices[0], [.12,.13,.11], atol=1e-14)
        self.assertEqual(name, 'sphere')
        self.assertEqual(faces.shape, (4, 3))
        self.assertEqual(exported[0]['motion'], 'dynamic')
        self.assertEqual(before, self.physical.read_bytes())
        self.assertEqual(before, (destination / exported[0]['mesh']).read_bytes())
        self.assertIn('body_frame', hashes)

    def test_bad_pose_timestamp_and_quaternions_are_rejected(self):
        self.write_body(time=.1)
        with self.assertRaisesRegex(ValueError, 'different saved times'):
            self.objects()
        for q in ([0,0,0,0], [2,0,0,0], [float('nan'),0,0,0], [1,0,0]):
            with self.subTest(q=q), self.assertRaises(ValueError):
                pose_arrays([0,0,0], q)

    def test_source_hash_mismatch_fails_before_reconstruction(self):
        self.physical.write_text(self.mesh_text + '# changed\n')
        out = self.root / 'out'
        with patch('rendering.rendering_pipeline.reconstruct') as backend:
            with self.assertRaisesRegex(ValueError, 'hash differs'):
                reconstruct_frame(self.records, 0., out, self.preset)
        backend.assert_not_called()
        self.assertFalse(out.exists())

    def test_recording_and_export_paths_cannot_escape(self):
        self.config['scene']['objects'][0]['asset'] = '../outside.json'
        with self.assertRaises(ValueError):
            self.objects()
        with self.assertRaises(ValueError):
            world_meshes(self.root, [{'id': 'sphere', 'mesh': '../outside.obj'}])

    def test_export_hash_mismatch_is_rejected(self):
        objects, _ = self.objects()
        destination = self.root / 'export'
        destination.mkdir()
        exported = export_objects(objects, destination)
        (destination / exported[0]['mesh']).write_text('changed')
        with self.assertRaisesRegex(ValueError, 'hash mismatch'):
            world_meshes(destination, exported)

    def test_native_sequence_inherits_pose_volume_and_remains_portable(self):
        out = self.root / 'sequence'
        with patch('rendering.rendering_pipeline.reconstruct', side_effect=self.fake_reconstruct):
            state = reconstruct_sequence(self.records, out, self.preset)
        frame = state['frames'][0]
        self.assertEqual(frame['objects'][0]['position_m'], self.body['position'])
        manifest = json.loads((out / 'frame_000000/manifest.json').read_text())
        self.assertAlmostEqual(manifest['represented_fluid_volume_m3'], .01**3)
        self.assertIn('body_frame', manifest['source_sha256'])
        self.assertEqual(manifest['tank_boundary']['wall_thickness_m'],.01)
        moved = self.root / 'moved'
        shutil.move(out, moved)
        loaded, _ = load_sequence(moved)
        self.assertEqual(len(world_meshes(moved, loaded['frames'][0]['objects'])), 1)

    def test_empty_objects_need_no_pose_file_and_unsupported_shapes_fail(self):
        self.assertEqual(recorded_objects(self.records, self.frame, 0., {'scene': {}}), ([], {}))
        self.config['scene']['objects'][0]['shape'] = 'sphere'
        with self.assertRaisesRegex(ValueError, 'physical mesh assets'):
            self.objects()

    def test_native_tank_has_all_wall_outline_edges(self):
        points, edges = tank_outline({'tank': self.config['scene']['tank'],
                                      'preparation': {'mode': 'native_3d'}})
        self.assertEqual(points.shape, (8, 3))
        self.assertEqual(edges.shape, (12, 2))

    def test_automatic_lengths_follow_recorded_resolution_and_support(self):
        for spacing, support in [(.005,.01), (.01,.02), (.02,.06)]:
            config = {'dimension': 3, 'sampling': {'particle_spacing': spacing},
                      'kernel': {'support_radius': support}}
            settings = experiment_preset(config)['reconstruction']
            self.assertEqual(settings['particle_radius_m'], spacing/2)
            self.assertEqual(settings['smoothing_length_m'], support/2)
            self.assertEqual(settings['cube_size_m'], spacing/4)

    def test_automatic_sequence_records_resolved_settings_and_explicit_override(self):
        with patch('rendering.rendering_pipeline.reconstruct', side_effect=self.fake_reconstruct):
            state = reconstruct_sequence(self.records, self.root/'auto')
            explicit = reconstruct_frame(self.records, 0., self.root/'explicit', self.preset)
        manifest = json.loads((self.root/'auto/frame_000000/manifest.json').read_text())
        self.assertEqual(state['preset'], experiment_preset(self.config))
        self.assertEqual(manifest['preset'], state['preset'])
        self.assertEqual(manifest['settings_source'], 'experiment_config')
        self.assertEqual(state['settings_source'], 'experiment_config')
        self.assertEqual(explicit['settings_source'], 'explicit_preset')
        self.assertEqual(explicit['preset'], self.preset)

    def test_auto_rejects_bad_lengths_and_does_not_guess_2d_depth(self):
        for value in [0, -1, True, float('nan'), float('inf')]:
            for block, key in [('sampling','particle_spacing'), ('kernel','support_radius')]:
                config = json.loads(json.dumps(self.config))
                config[block][key] = value
                with self.subTest(block=block, value=value), self.assertRaises(ValueError):
                    experiment_preset(config)
        with self.assertRaisesRegex(ValueError, 'explicit extrusion preset'):
            experiment_preset({'dimension': 2})

    def test_recorded_wall_thickness_takes_precedence_over_render_defaults(self):
        path=self.records/'metadata.json'
        data=json.loads(path.read_text())
        data['rigid_contact']={'resolved_wall_thickness':.014}
        path.write_text(json.dumps(data))
        with patch('rendering.rendering_pipeline.reconstruct',side_effect=self.fake_reconstruct):
            result=reconstruct_frame(self.records,0.,self.root/'wall_test',self.preset)
        self.assertEqual(result['tank_boundary']['wall_thickness_m'],.014)
        self.assertEqual(result['tank_boundary']['thickness_source'],
                         'metadata.rigid_contact.resolved_wall_thickness')


if __name__ == '__main__':
    unittest.main()
