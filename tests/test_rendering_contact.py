"""Geometric guarantees of the optional rendering-only solid contact fit."""
import unittest
import json
import hashlib
from pathlib import Path
import tempfile
from unittest.mock import patch
import numpy as np
import trimesh
from rendering.contact import ContactSettings, fit_contact, correct_frame, correct_sequence
from rendering.reconstruction import mesh_statistics


class ContactTests(unittest.TestCase):
    def geometry(self, gap=.002):
        solid = trimesh.creation.icosphere(subdivisions=2, radius=.05)
        cavity = trimesh.Trimesh(vertices=solid.vertices*(.05+gap)/.05,
                                faces=solid.faces[:, ::-1], process=False)
        outer = trimesh.creation.box(extents=[.3, .3, .3])
        water = trimesh.util.concatenate([outer, cavity])
        return np.asarray(water.vertices), np.asarray(water.faces), solid, len(outer.vertices)

    def test_closes_inner_cavity_and_leaves_outer_surface_exactly_fixed(self):
        v, f, solid, n = self.geometry()
        before = v.copy()
        adjusted, report = fit_contact(v, f, [('solid', solid.vertices, solid.faces)], ContactSettings())
        np.testing.assert_array_equal(v, before)
        np.testing.assert_array_equal(adjusted[:n], v[:n])
        # The original 2mm cavity becomes a small intentional overlap.
        self.assertGreater(np.median(np.linalg.norm(v[n:], axis=1)), .0519)
        self.assertLess(np.median(np.linalg.norm(adjusted[n:], axis=1)), .05)
        self.assertEqual(report[0]['flipped_faces'], 0)
        self.assertGreater(report[0]['changed_vertices'], 0)

    def test_preserves_larger_cavity(self):
        v, f, solid, _ = self.geometry(gap=.01)
        adjusted, report = fit_contact(v, f, [('solid', solid.vertices, solid.faces)], ContactSettings())
        np.testing.assert_array_equal(adjusted, v)
        self.assertEqual(report[0]['changed_vertices'], 0)

    def test_collapsed_distant_component_does_not_poison_contact_fit(self):
        v,f,solid,_=self.geometry()
        offset=len(v)
        # A topologically closed, zero-area component can survive mesh cleanup.
        # Its undefined normals are far from contact and must remain untouched.
        extra=np.repeat([[.12,.12,.12]],4,axis=0)
        tetra=np.array([[0,2,1],[0,1,3],[0,3,2],[1,2,3]])+offset
        vertices=np.vstack([v,extra]);faces=np.vstack([f,tetra])
        adjusted,report=fit_contact(vertices,faces,[('solid',solid.vertices,solid.faces)],ContactSettings())
        self.assertTrue(np.isfinite(adjusted).all())
        np.testing.assert_array_equal(adjusted[offset:],extra)
        self.assertEqual(report[0]['original_zero_area_faces'],4)
        self.assertEqual(report[0]['skipped_invalid_normal_vertices'],4)

    def test_positive_clearance_preserves_a_small_gap(self):
        v, f, solid, n = self.geometry()
        adjusted, _ = fit_contact(v, f, [('solid', solid.vertices, solid.faces)],
                                  ContactSettings(clearance_m=.0002))
        radius = np.median(np.linalg.norm(adjusted[n:], axis=1))
        self.assertGreater(radius, .05)
        self.assertLess(radius, .0503)

    def test_pose_equivariance(self):
        v, f, solid, _ = self.geometry()
        settings = ContactSettings()
        a, _ = fit_contact(v, f, [('s', solid.vertices, solid.faces)], settings)
        r = trimesh.transformations.rotation_matrix(.7, [1, 2, 3])[:3, :3]
        t = np.array([.2, .15, -.1])
        b, _ = fit_contact(v@r.T+t, f, [('s', solid.vertices@r.T+t, solid.faces)], settings)
        np.testing.assert_allclose(b, a@r.T+t, atol=1e-12)

    def test_no_solids_is_noop(self):
        v, f, _, _ = self.geometry()
        adjusted, report = fit_contact(v, f, [], ContactSettings())
        np.testing.assert_array_equal(adjusted, v)
        self.assertEqual(report, [])

    def test_invalid_profile(self):
        for settings in (ContactSettings(clearance_m=float('nan')),
                         ContactSettings(clearance_m=.01), ContactSettings(fit_distance_m=0),
                         ContactSettings(fit_distance_m=.006)):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                settings.validate()

    def test_frame_preserves_raw_mesh_and_selects_a_separate_render_mesh(self):
        v, f, solid, _ = self.geometry()
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            solid.export(root/'solid.obj')
            trimesh.Trimesh(v, f, process=False).export(root/'water.obj')
            raw = (root/'water.obj').read_bytes()
            manifest = dict(preparation={'mode':'native_3d'},
                reconstruction={'mesh':mesh_statistics(root/'water.obj')},
                objects=[dict(id='solid', mesh='solid.obj',
                    mesh_sha256=hashlib.sha256((root/'solid.obj').read_bytes()).hexdigest(),
                    position_m=[0,0,0], orientation_wxyz=[1,0,0,0])])
            (root/'manifest.json').write_text(json.dumps(manifest))
            result = correct_frame(root, ContactSettings())
            self.assertEqual((root/'water.obj').read_bytes(), raw)
            self.assertEqual(result['reconstruction'], manifest['reconstruction'])
            self.assertEqual(result['render_mesh'], 'water_contact.obj')
            self.assertTrue((root/'water_contact.obj').is_file())
            self.assertEqual(result['contact_correction']['source_sha256'], hashlib.sha256(raw).hexdigest())
            with self.assertRaises(ValueError):
                correct_frame(root, ContactSettings())

    def test_resume_keeps_verified_completed_frames_and_rejects_profile_drift(self):
        v,f,solid,_=self.geometry()
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);frames=[]
            for i in range(2):
                folder=root/f'frame_{i:06d}';folder.mkdir()
                solid.export(folder/'solid.obj')
                trimesh.Trimesh(v,f,process=False).export(folder/'water.obj')
                (folder/'particles.vtk').touch()
                manifest=dict(preparation={'mode':'native_3d'},
                    reconstruction={'mesh':mesh_statistics(folder/'water.obj')},
                    objects=[dict(id='solid',mesh='solid.obj',
                        mesh_sha256=hashlib.sha256((folder/'solid.obj').read_bytes()).hexdigest(),
                        position_m=[0,0,0],orientation_wxyz=[1,0,0,0])])
                (folder/'manifest.json').write_text(json.dumps(manifest))
                prefix=folder.name
                frames.append(dict(time_s=i*.1,mesh=prefix+'/water.obj',particles=prefix+'/particles.vtk'))
            (root/'sequence.json').write_text(json.dumps(dict(status='completed',frames=frames)))
            calls=[]
            def interrupted(folder,settings):
                calls.append(folder)
                if len(calls)==2:raise RuntimeError('interrupted')
                return correct_frame(folder,settings)
            with patch('rendering.contact.correct_frame',side_effect=interrupted):
                with self.assertRaises(RuntimeError):correct_sequence(root,ContactSettings())
            first=(root/'frame_000000/water_contact.obj').read_bytes()
            with self.assertRaises(ValueError):
                correct_sequence(root,ContactSettings(clearance_m=-.0003),resume=True)
            state=correct_sequence(root,ContactSettings(),resume=True)
            self.assertEqual(state['status'],'completed')
            self.assertEqual((root/'frame_000000/water_contact.obj').read_bytes(),first)
            self.assertTrue((root/'frame_000001/water_contact.obj').exists())
            self.assertEqual(state['frames'][0]['original_mesh'],'frame_000000/water.obj')
            self.assertNotIn('error',state)
