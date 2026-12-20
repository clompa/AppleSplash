"""Small correctness fixtures. No C++ simulations or long training jobs.

Run with the learning environment and PYTHONPATH=operator_learning. Tests use
synthetic recorded files, then exercise the actual official GAOT on eight points.
"""
import copy
import csv
import json
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import torch

from data import PairSampler, State, Trajectory, fit_statistics
from evaluate import evaluate_trajectory
from export_dataset import export_one
from generate_dataset import scene
from geometry import radius_graph
from model import WaterSphereGAOT
from prepare_training_suite import digest
from predict import initial_state
from compare_schedules import summarize, use_common_probes
from train import water_score


def fixture(root):
    """Two frames with nonzero prepared velocity and a quaternion sign change."""
    suite, outputs, dataset = root / 'suite', root / 'outputs', root / 'dataset'
    suite.mkdir()
    run = outputs / 'fixture'
    records = run / 'records'
    records.mkdir(parents=True)
    (run / 'operator_learning').mkdir()
    q = np.array([[x, y, z] for x in [.07, .09] for y in [.07, .09] for z in [.07, .09]])
    v = np.full_like(q, .02)
    cfg = scene((.16, .16), .06, duration=.02, dt=.000625)
    cfg['sampling']['expected_particle_count'] = len(q)
    (suite / 'case.json').write_text(json.dumps(cfg))
    (records / 'config.json').write_text(json.dumps(cfg))
    (suite / 'water.json').write_text(json.dumps({'particles': [
        {'id': i, 'position': x.tolist(), 'velocity': velocity.tolist()}
        for i, (x, velocity) in enumerate(zip(q, v))]}))
    water_hash = digest(suite / 'water.json')
    row = {'id': 'fixture', 'split': 'calibration', 'resolution': 'train',
           'config': 'case.json', 'sha256': digest(suite / 'case.json'), 'particle_count': len(q)}
    manifest = {'campaign': 'fixture', 'rows': [row], 'teacher_source_sha256': {'teacher.cpp': 'hash'},
                'water_states': {'train': {'file': 'water.json', 'sha256': water_hash}}}
    (run / 'status.json').write_text(json.dumps({'state': 'completed'}))
    (run / 'provenance.json').write_text(json.dumps({
        'source_sha256': manifest['teacher_source_sha256'], 'initial_water_state_sha256': water_hash}))
    (run / 'operator_learning/case.json').write_text(json.dumps(row))
    summary = {'status': 'completed', 'particle_count': len(q), 'removed_particle_count': 0,
               'density_nonconverged_steps': 0, 'divergence_nonconverged_steps': 0,
               'wall_penetration_steps': 0, 'rigid_contact_failures': 0,
               'peak_compression_max': .001, 'fluid_object_peak_inside_count': 0,
               'fluid_object_max_penetration': 0}
    (records / 'summary.json').write_text(json.dumps(summary))
    (records / 'particle_removals.jsonl').touch()
    (records / 'frames.csv').write_text('time,file\n0,frame_0.csv\n0.02,frame_1.csv\n')
    header = ['id', 'x', 'y', 'z', 'vx', 'vy', 'vz', 'density', 'density_error',
              'divergence', 'support', 'fluid_neighbors', 'boundary_neighbors']
    for index in range(2):
        with (records / f'frame_{index}.csv').open('w') as f:
            writer = csv.writer(f)
            writer.writerow(header)
            for i, (x, velocity) in enumerate(zip(q + .001 * index, v + .01 * index)):
                writer.writerow([i, *x, *velocity, 1000, 0, 0, 1, 4, 0])
        body = {'id': 'sphere', 'position': [.16, .27, .16], 'linear_velocity': [0, -.1*index, 0],
                'orientation': [1, 0, 0, 0] if index == 0 else [-np.cos(.05), 0, -np.sin(.05), 0],
                'angular_velocity': [0, .1*index, 0]}
        (records / f'frame_{index}_bodies.json').write_text(json.dumps({
            'time': .02*index, 'bodies': [dict(body, id='tank'), body]}))
    return suite, manifest, row, outputs, dataset, q, v


class ExportTests(unittest.TestCase):
    def test_roundtrip_preserves_prepared_motion_ids_and_quaternion_equivalence(self):
        with tempfile.TemporaryDirectory() as td:
            suite, manifest, row, outputs, dataset, q, v = fixture(Path(td))
            destination = export_one(suite, manifest, row, outputs, dataset)
            trajectory = Trajectory(destination)
            np.testing.assert_array_equal(trajectory.water[0, :, :3], 0)
            np.testing.assert_allclose(trajectory.water[0, :, 3:], v, atol=1e-8)
            np.testing.assert_allclose(trajectory.reference + trajectory.water[1, :, :3], q + .001, atol=1e-8)
            original = np.load(destination / 'quaternion_original.npy')
            self.assertLess(original[1, 0], 0)
            self.assertGreater(trajectory.sphere[1, 6], 0)
            self.assertAlmostEqual(abs(np.dot(original[1], trajectory.sphere[1, 6:10])), 1, places=6)
            self.assertEqual(export_one(suite, manifest, row, outputs, dataset), destination)
            water = np.load(destination / 'water.npy').copy()
            water[0, 0, 0] = 1
            np.save(destination / 'water.npy', water)
            with self.assertRaisesRegex(ValueError, 'corrupted'):
                export_one(suite, manifest, row, outputs, dataset)

    def test_active_and_wrong_teacher_runs_are_rejected_before_export(self):
        with tempfile.TemporaryDirectory() as td:
            suite, manifest, row, outputs, dataset, _, _ = fixture(Path(td))
            status = outputs / 'fixture/status.json'
            status.write_text(json.dumps({'state': 'running'}))
            with self.assertRaisesRegex(ValueError, 'Only completed'):
                export_one(suite, manifest, row, outputs, dataset)
            self.assertFalse(dataset.exists())
            status.write_text(json.dumps({'state': 'completed'}))
            manifest['teacher_source_sha256']['teacher.cpp'] = 'different'
            with self.assertRaisesRegex(ValueError, 'Teacher source mismatch'):
                export_one(suite, manifest, row, outputs, dataset)

    def test_export_rejects_missing_material_ids(self):
        with tempfile.TemporaryDirectory() as td:
            suite, manifest, row, outputs, dataset, _, _ = fixture(Path(td))
            frame = outputs / 'fixture/records/frame_1.csv'
            lines = frame.read_text().splitlines()
            frame.write_text('\n'.join(lines[:-1]) + '\n')
            with self.assertRaisesRegex(ValueError, 'rejected teacher'):
                export_one(suite, manifest, row, outputs, dataset)

    def test_export_checks_recorded_timestep_not_just_the_campaign_receipt(self):
        with tempfile.TemporaryDirectory() as td:
            suite, manifest, row, outputs, dataset, _, _ = fixture(Path(td))
            path = outputs / 'fixture/records/config.json'
            cfg = json.loads(path.read_text())
            cfg['time']['initial_dt'] = .0005
            path.write_text(json.dumps(cfg))
            with self.assertRaisesRegex(ValueError, 'Recorded teacher setting differs'):
                export_one(suite, manifest, row, outputs, dataset)

    def test_loader_rejects_relabeling_a_calibration_case_as_training(self):
        with tempfile.TemporaryDirectory() as td:
            args = fixture(Path(td))
            destination = export_one(*args[:5])
            path = destination / 'metadata.json'
            metadata = json.loads(path.read_text())
            metadata['case']['split'] = 'train'
            path.write_text(json.dumps(metadata))
            with self.assertRaisesRegex(ValueError, 'frozen dataset manifest'):
                Trajectory(destination)


class PairTests(unittest.TestCase):
    def test_pairs_are_reproducible_forward_and_cover_short_long_and_odd_frames(self):
        trajectory = SimpleNamespace(time=np.arange(201)*.02)
        a, b = PairSampler([trajectory], 4), PairSampler([trajectory], 4)
        pairs = [a.sample()[1:] for _ in range(2000)]
        self.assertEqual(pairs, [b.sample()[1:] for _ in range(2000)])
        self.assertTrue(all(0 <= i < j <= 200 for i, j in pairs))
        self.assertTrue({1, 2, 4, 8}.issubset({j-i for i, j in pairs}))
        self.assertTrue(any(j-i > 100 for i, j in pairs))
        self.assertTrue(any(i % 2 for i, j in pairs))

    def test_statistics_refuse_validation_or_test_and_keep_quaternions_unscaled(self):
        trajectory = SimpleNamespace(case={'split': 'validation'})
        with self.assertRaisesRegex(ValueError, 'only train'):
            fit_statistics([trajectory])
        with tempfile.TemporaryDirectory() as td:
            args = fixture(Path(td))
            t = Trajectory(export_one(*args[:5]))
            stats = fit_statistics([t], debug=True)
            self.assertEqual(stats['mean'][12:16], [0]*4)
            self.assertEqual(stats['scale'][12:16], [1]*4)
            self.assertTrue(all(v > 0 for v in stats['scale']))


class ModelTests(unittest.TestCase):
    def test_geometry_cached_during_inference_can_be_reused_for_cpu_training(self):
        with tempfile.TemporaryDirectory() as td:
            args = fixture(Path(td))
            trajectory = Trajectory(export_one(*args[:5]))
            config = {'coordinate_mode': 'current', 'latent_grid': [2, 4, 2],
                      'latent_extent_m': [.32, .4, .32], 'radius_m': .15,
                      'lifting_channels': 24, 'graph_width': 8, 'transformer_width': 16, 'layers': 1}
            model = WaterSphereGAOT(trajectory.reference, fit_statistics([trajectory], debug=True), config)
            source = trajectory.state(1, 'cpu')  # Moved coordinates use the cache.
            center = torch.tensor(trajectory.initial_center).unsqueeze(0)
            with torch.inference_mode():
                model(source, .02, .02, center)
            self.assertTrue(model.geometry_cache.entries)
            prediction = model(source, .02, .02, center)
            model.loss(prediction, trajectory.state(0, 'cpu'))[0].backward()
            self.assertTrue(any(p.grad is not None and torch.count_nonzero(p.grad)
                                for p in model.parameters()))

    def test_optional_local_readout_updates_water_only_and_receives_gradients(self):
        with tempfile.TemporaryDirectory() as td:
            args = fixture(Path(td))
            trajectory = Trajectory(export_one(*args[:5]))
            config = {'latent_grid': [2, 2, 2], 'radius_m': 1, 'lifting_channels': 24,
                      'graph_width': 8, 'transformer_width': 16, 'layers': 1,
                      'local_water_readout_channels': 8}
            model = WaterSphereGAOT(trajectory.reference, fit_statistics([trajectory], debug=True), config)
            current = trajectory.state(0, 'cpu')
            center = torch.tensor(trajectory.initial_center).unsqueeze(0)
            # Both heads start at zero, so this optional path also starts at persistence.
            prediction = model(current, 0, .02, center)
            torch.testing.assert_close(prediction.water, current.water)
            torch.testing.assert_close(prediction.sphere, current.sphere)
            model.loss(prediction, trajectory.state(1, 'cpu'))[0].backward()
            self.assertGreater(torch.count_nonzero(model.local_water_readout[-1].weight.grad), 0)
            with torch.no_grad():
                model.local_water_readout[-1].bias.fill_(1)
            prediction = model(current, 0, .02, center)
            torch.testing.assert_close(prediction.sphere, current.sphere)
            torch.testing.assert_close(prediction.water-current.water,
                                       model.scale[:6].view(1, 1, 6).expand_as(current.water))

    def test_current_coordinates_use_source_positions_and_cache_coordinate_values(self):
        with tempfile.TemporaryDirectory() as td:
            args = fixture(Path(td))
            trajectory = Trajectory(export_one(*args[:5]))
            stats = fit_statistics([trajectory], debug=True)
            config = {'coordinate_mode': 'current', 'latent_grid': [2, 4, 2],
                      'latent_extent_m': [.32, .4, .32], 'radius_m': .15,
                      'lifting_channels': 24, 'graph_width': 8, 'transformer_width': 16, 'layers': 1,
                      'node_embedding': True}
            model = WaterSphereGAOT(trajectory.reference, stats, config)
            self.assertEqual(model.graph_statistics['encoder']['min_degree'], 0)  # Air is allowed.
            current = trajectory.state(0, 'cpu')
            center = torch.tensor(trajectory.initial_center).unsqueeze(0)
            actual = model(current, 0, .02, center)
            self.assertTrue(torch.isfinite(actual.water).all())
            seen = []

            def capture(**kwargs):
                seen.append((kwargs['xcoord'].clone(), kwargs['query_coord'].clone()))
                return torch.zeros(1, 8, 19)
            model.backbone.forward = capture
            for shift in [.001, .001, .002]:
                displaced = current.water.clone()
                displaced[:, :, 0] += shift
                model(State(displaced, current.sphere), 0, .02, center)
                expected = model.q.clone()
                expected[:, 0] += shift / .32
                torch.testing.assert_close(seen[-1][0], expected)
                torch.testing.assert_close(seen[-1][1], expected)
            self.assertEqual(len(model.geometry_cache.entries), 2)  # Same size, different values.

    def test_secant_updates_scale_with_actual_lead_and_train_per_interval_rates(self):
        with tempfile.TemporaryDirectory() as td:
            args = fixture(Path(td))
            trajectory = Trajectory(export_one(*args[:5]))
            config = {'stepper': 'secant', 'reference_step_s': .02,
                      'latent_grid': [2, 2, 2], 'radius_m': 1, 'lifting_channels': 24,
                      'graph_width': 8, 'transformer_width': 16, 'layers': 1}
            model = WaterSphereGAOT(trajectory.reference, fit_statistics([trajectory], debug=True), config)
            def constant_rate(**kwargs):
                rate = torch.zeros(1, 8, 19)
                rate[:, :, 0] = 1  # Constant displacement/interval in normalized units.
                rate[:, :, 6] = 1  # Constant sphere-center increment/interval.
                return rate
            model.backbone.forward = constant_rate
            current = trajectory.state(0, 'cpu')
            center = torch.tensor(trajectory.initial_center).unsqueeze(0)
            a, b = [model(current, 0, lead, center) for lead in [.02, .04]]
            torch.testing.assert_close(b.water-current.water, 2*(a.water-current.water))
            la, _ = model.loss(a, current, lead_time=.02)
            lb, _ = model.loss(b, current, lead_time=.04)
            torch.testing.assert_close(la, lb)

    def test_3d_embedding_size_error_is_explained_before_building_graphs(self):
        config = {'latent_grid': [2, 2, 2], 'lifting_channels': 32,
                  'transformer_width': 16, 'layers': 1, 'radius_m': 1}
        with self.assertRaisesRegex(ValueError, 'multiple of 3'):
            WaterSphereGAOT(np.zeros((8, 3)), {}, config)

    def test_radius_graph_matches_brute_force_without_a_32_neighbor_cap(self):
        torch.manual_seed(1)
        points, queries = torch.rand(80, 3), torch.rand(7, 3)
        radius = .95
        graph = radius_graph(points, queries, radius)
        for i in range(len(queries)):
            start, end = graph['neighbors_row_splits'][i:i+2]
            actual = graph['neighbors_index'][start:end].sort().values
            expected = torch.nonzero(torch.linalg.vector_norm(points-queries[i], dim=1) <= radius).flatten()
            torch.testing.assert_close(actual, expected)
        self.assertGreater(int(graph['neighbors_row_splits'].diff().max()), 32)

    def test_official_3d_forward_backward_no_input_mutation_and_quaternion_sign_loss(self):
        with tempfile.TemporaryDirectory() as td:
            args = fixture(Path(td))
            trajectory = Trajectory(export_one(*args[:5]))
            stats = fit_statistics([trajectory], debug=True)
            stats['scale'][7] = .035  # A much larger y variance must not hide y error.
            config = {'latent_grid': [2, 2, 2], 'radius_m': 1, 'lifting_channels': 24,
                      'graph_width': 8, 'transformer_width': 16, 'layers': 1}
            model = WaterSphereGAOT(trajectory.reference, stats, config)
            current, target = trajectory.state(0, 'cpu'), trajectory.state(1, 'cpu')
            original = State(current.water.clone(), current.sphere.clone())
            q = model.q.clone()
            center = torch.tensor(trajectory.initial_center).unsqueeze(0)
            prediction = model(current, 0, .02, center)
            self.assertEqual(prediction.water.shape, (1, 8, 6))
            torch.testing.assert_close(prediction.sphere[:, 6:10].norm(dim=-1), torch.ones(1))
            loss, _ = model.loss(prediction, target)
            opposite = target.sphere.clone()
            opposite[:, 6:10] *= -1
            sign_loss, _ = model.loss(prediction, State(target.water, opposite))
            torch.testing.assert_close(loss, sign_loss)
            loss.backward()
            gradients = [p.grad for p in model.parameters() if p.grad is not None]
            self.assertTrue(gradients and all(torch.isfinite(g).all() for g in gradients))
            self.assertTrue(any(torch.count_nonzero(g) > 0 for g in gradients))
            # The zero-initialized residual head intentionally blocks upstream
            # gradients on step one. After updating it, gradients must reach both
            # the graph encoder and transformer, not just the output bias.
            optimizer = torch.optim.SGD(model.parameters(), lr=1e-5)
            optimizer.step()
            optimizer.zero_grad(set_to_none=True)
            second = model(current, 0, .02, center)
            second_loss, _ = model.loss(second, target)
            second_loss.backward()
            for component in [model.backbone.encoder, model.backbone.processor]:
                self.assertTrue(any(p.grad is not None and torch.count_nonzero(p.grad) > 0
                                    for p in component.parameters()))
            torch.testing.assert_close(model.q, q)
            torch.testing.assert_close(current.water, original.water)
            torch.testing.assert_close(current.sphere, original.sphere)
            self.assertNotIn('q', model.state_dict())  # Geometry is not learned weights.
            x_error, y_error = target.sphere.clone(), target.sphere.clone()
            x_error[:, 0] += .001
            y_error[:, 1] += .001
            _, x_blocks = model.loss(State(target.water, x_error), target)
            _, y_blocks = model.loss(State(target.water, y_error), target)
            torch.testing.assert_close(x_blocks['sphere_center'], y_blocks['sphere_center'])


class InitialStateTests(unittest.TestCase):
    def test_new_drop_preserves_prepared_motion_and_starts_a_stationary_sphere(self):
        saved = {'particles': [{'id': 0, 'position': [.1, .2, .3], 'velocity': [.01, -.02, .03]}]}
        reference, state = initial_state(saved, [.16, .31, .16], 'cpu')
        np.testing.assert_array_equal(reference, [[.1, .2, .3]])
        torch.testing.assert_close(state.water, torch.tensor([[[0, 0, 0, .01, -.02, .03]]]))
        torch.testing.assert_close(state.sphere, torch.tensor([[.16, .31, .16, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0]]))
        saved['particles'][0]['id'] = 1
        with self.assertRaisesRegex(ValueError, 'ordered'):
            initial_state(saved, [.16, .31, .16], 'cpu')


class FeedbackTests(unittest.TestCase):
    def test_water_checkpoint_score_requires_both_water_errors_to_improve(self):
        baseline = {'water_position_rmse_m': .01, 'water_velocity_rmse_m_s': .1}
        improved = {'water_position_rmse_m': .005, 'water_velocity_rmse_m_s': .08}
        self.assertAlmostEqual(water_score(improved, baseline), .8)
        improved['water_velocity_rmse_m_s'] = .11
        self.assertAlmostEqual(water_score(improved, baseline), 1.1)

    def test_schedule_comparison_uses_identical_times_instead_of_quiet_frame_bias(self):
        def row(lead, values):
            frames = [{'time': time, 'water_position_rmse_m': error, 'sphere_center_error_m': error}
                      for time, error in values]
            results = [{'completed': True, 'frames': frames,
                        'mean': {key: np.mean([f[key] for f in frames]) for key in frames[0] if key != 'time'}}]
            return {'mode': 'direct', 'lead_steps': lead, 'results': results, 'summary': summarize(results)}
        report = {'schedules': [row(1, [(.02, 0), (.04, 2)]), row(2, [(.04, 2)])], 'persistence': []}
        self.assertNotEqual(report['schedules'][0]['summary'], report['schedules'][1]['summary'])
        use_common_probes(report)
        self.assertEqual(report['comparison_times_s'], [.04])
        self.assertEqual(report['schedules'][0]['summary'], report['schedules'][1]['summary'])

    def test_schedule_ranking_refuses_partial_rollouts(self):
        metrics = {'water_position_rmse_m': .01, 'sphere_center_error_m': .02}
        rows = [{'completed': True, 'mean': metrics}, {'completed': False, 'mean': metrics}]
        self.assertIsNone(summarize(rows)['position_score_m'])
        rows[1]['completed'] = True
        rows[1]['mean'] = {'water_position_rmse_m': .03, 'sphere_center_error_m': .04}
        self.assertAlmostEqual(summarize(rows)['position_score_m'], .05)

    def model_and_trajectory(self):
        class FakeModel(torch.nn.Module):
            def __init__(self):
                super().__init__()
                self.q = torch.zeros(2, 3)
                self.inputs = []

            def forward(self, current, start, lead, center):
                self.inputs.append(float(current.water[0, 0, 0]))
                return State(current.water + 1, current.sphere)

        class FakeTrajectory:
            time = np.arange(4)*.02
            reference = np.zeros((2, 3))
            initial_center = np.zeros(3, dtype=np.float32)
            case = {'id': 'fake', 'split': 'calibration'}

            def state(self, index, device):
                sphere = torch.zeros(1, 13, device=device)
                sphere[:, 6] = 1
                return State(torch.full((1, 2, 6), float(10*index), device=device), sphere)
        return FakeModel(), FakeTrajectory()

    def test_autonomous_feedback_never_resets_to_future_teacher_state(self):
        for mode, expected in [('rollout', [0, 1, 2]), ('direct', [0, 0, 0]),
                               ('teacher-forced', [0, 10, 20])]:
            model, trajectory = self.model_and_trajectory()
            result = evaluate_trajectory(model, trajectory, mode, lead_steps=1, max_time=.06)
            self.assertTrue(result['completed'])
            self.assertEqual(model.inputs, expected)

    def test_failed_rollout_is_reported_without_a_teacher_reset(self):
        model, trajectory = self.model_and_trajectory()
        original = model.forward

        def fail_second(current, start, lead, center):
            if model.inputs:
                raise FloatingPointError('deliberate fixture failure')
            return original(current, start, lead, center)
        model.forward = fail_second
        result = evaluate_trajectory(model, trajectory, lead_steps=1, max_time=.06)
        self.assertFalse(result['completed'])
        self.assertEqual(len(result['frames']), 1)
        self.assertEqual(result['failure']['frame'], 2)
        self.assertEqual(model.inputs, [0])


if __name__ == '__main__':
    torch.set_num_threads(1)
    unittest.main()
