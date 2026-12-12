"""Library surface samples with independent spacing, coverage, and placement checks."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import igl
import numpy as np
from scipy.spatial import cKDTree
from .offset import SIGN


def blue_noise(vertices, faces, spacing, seed):
    """Call libigl in a child process and assign stable IDs by coordinate sorting.

    The radius argument is the minimum Euclidean point separation in metres,
    not a fluid radius or an SPH support radius. Bound native candidate allocation
    before calling the library; its estimate is roughly 30 times packing capacity.
    """
    if not np.isfinite(spacing) or spacing <= 0:
        raise ValueError('Sampling spacing must be finite and positive')
    area = .5 * igl.doublearea(vertices, faces).sum()
    with np.errstate(divide='ignore', over='ignore', invalid='ignore'):
        candidates = 30 * 2 / np.sqrt(3) * area / np.square(spacing)
    if not np.isfinite(candidates) or not 1 <= candidates <= 2000000:
        raise ValueError('Spacing gives an unsupported candidate estimate (need 1 through 2000000)')
    with TemporaryDirectory(prefix='apple-blue-noise-') as temporary:
        source, output = Path(temporary) / 'mesh.npz', Path(temporary) / 'samples.npz'
        np.savez(source, vertices=vertices, faces=faces)
        command = [sys.executable, '-m', 'mesh_sampling.blue_noise_worker', str(source),
                   str(output), str(seed), str(spacing)]
        # Run from the worktree so module imports do not depend on caller cwd.
        try:
            result = subprocess.run(command, cwd=Path(__file__).resolve().parents[1],
                                    capture_output=True, text=True, timeout=180)
        except subprocess.TimeoutExpired as error:
            raise RuntimeError('libigl sampling worker exceeded its 180-second limit') from error
        if result.returncode:
            raise RuntimeError('libigl sampling worker failed: ' + result.stderr.strip())
        with np.load(output, allow_pickle=False) as arrays:
            data = {name: arrays[name] for name in ('positions', 'face_ids', 'barycentric')}

    # The seed fixes generation; sorting fixes exported sample IDs within the asset.
    points = data['positions']
    if len(points) < 2 or not np.isfinite(points).all():
        raise ValueError('Sampler must produce at least two finite surface points')
    order = np.lexsort((points[:, 2], points[:, 1], points[:, 0]))
    return {name: value[order] for name, value in data.items()}


def distribution_summary(values):
    """Distance statistics in metres; maxima are finite-query measurements."""
    return {'count': len(values), 'min_m': float(values.min()), 'mean_m': float(values.mean()),
            'p95_m': float(np.percentile(values, 95)), 'max_m': float(values.max())}


def measure_samples(points, inset, request):
    """Measure samples independently of the blue-noise generator.

    Surface vertices, all triangle centroids, and separately seeded area probes
    detect coverage holes. Nearest-sample distances use Euclidean geometry.
    Physical-mesh distances check actual inward placement and requested inset.
    """
    spacing = request.settings['target_spacing_m']
    settings = request.settings['sampling']
    tree = cKDTree(points)
    nearest = tree.query(points, k=2, workers=1)[0][:, 1]
    # This separate wrapper accepts a signed 32-bit seed. Keep diagnostic probes
    # separate from blue-noise generation and record the effective probe seed.
    probe_seed = (request.settings['seed'] ^ 0x9E3779B9) & 0x7FFFFFFF
    _, _, random_probes = igl.random_points_on_mesh(settings['probe_count'],
                                                  inset.vertices, inset.faces, seed=probe_seed)
    centroids = inset.vertices[inset.faces].mean(axis=1)
    probes = np.vstack((inset.vertices, centroids, random_probes))
    coverage = tree.query(probes, workers=1)[0]

    # Query original triangles, independently of barycentric output from sampling.
    surface_distance = igl.point_mesh_squared_distance(points, inset.vertices, inset.faces)[0]
    surface_distance = np.sqrt(np.maximum(surface_distance, 0))
    physical_distance = igl.signed_distance(points, inset.physical_vertices,
                                           inset.physical_faces, SIGN)[0]
    offset_errors = np.abs(physical_distance + request.settings['inward_offset_m'])
    report = {'nearest_neighbor': distribution_summary(nearest),
              'inset_surface_distance': distribution_summary(surface_distance),
              'physical_offset_error': distribution_summary(offset_errors),
              'not_strictly_inside_count': int((physical_distance >= 0).sum()),
              'coverage': distribution_summary(coverage), 'probe_seed': probe_seed,
              'probe_populations': {'vertices': len(inset.vertices),
                  'triangle_centroids': len(inset.faces), 'random_surface': len(random_probes)},
              'issues': []}

    # Use only a small roundoff allowance for separation and mesh membership.
    numerical = max(float(np.ptp(inset.vertices, axis=0).max()) * 1e-12, spacing * 1e-8)
    report['numerical_tolerance_m'] = numerical
    if nearest.min() < spacing - numerical:
        report['issues'].append('Minimum sample separation is below the requested spacing')
    if coverage.max() > settings['coverage_tolerance_m']:
        report['issues'].append('Measured coverage distance exceeds sampling tolerance')
    if surface_distance.max() > numerical:
        report['issues'].append('Samples do not lie on the accepted inset mesh')
    if (not np.isfinite(physical_distance).all() or not np.isfinite(coverage).all() or
            not np.isfinite(surface_distance).all()):
        raise ValueError('Sample verification produced nonfinite distances')
    if report['not_strictly_inside_count']:
        report['issues'].append('Some samples are not strictly inside the physical solid')
    if offset_errors.max() > request.settings['offset']['error_tolerance_m']:
        report['issues'].append('Sample inward-offset error exceeds the accepted inset tolerance')
    return report, {'nearest_distances': nearest, 'coverage_probes': probes,
                     'coverage_distances': coverage}


def create_samples(inset, request):
    """Generate points only on an accepted inset; report quality failures explicitly."""
    if not inset.report['inset_checks_passed']:
        raise ValueError('Sampling requires an accepted inset surface')
    if 'sampling' not in request.settings:
        raise ValueError('Sampling requires an explicit sampling settings block')
    arrays = blue_noise(inset.vertices, inset.faces, request.settings['target_spacing_m'],
                         request.settings['seed'])
    measurements, diagnostics = measure_samples(arrays['positions'], inset, request)
    arrays.update(diagnostics)
    accepted = not measurements['issues']
    report = {'stage': 'boundary_samples', 'status': 'completed' if accepted else 'failed',
              'sampling_checks_passed': accepted, 'sample_count': len(arrays['positions']),
              'method': 'libigl.blue_noise; no relaxation', 'frame': 'physical_body_com',
              'coordinate_units': 'm', 'up_axis': 'y', 'seed': request.settings['seed'],
              'target_spacing_m': request.settings['target_spacing_m'],
              'inward_offset_m': request.settings['inward_offset_m'],
              'sampling_settings': request.settings['sampling'],
              'measurements': measurements, 'issues': measurements['issues'],
              'reproducibility': 'Seeded Linux libigl 2.6.3 worker; same recorded runtime required',
              'dynamic_body_ready': False}
    return arrays, report
