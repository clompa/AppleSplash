"""Inward level surfaces from libigl, in the physical solid's unchanged body frame."""
import igl
import numpy as np
import trimesh
from .validation import solid_checks

SIGN = igl.SIGNED_DISTANCE_TYPE_PSEUDONORMAL


def cleanup_generated(vertices, faces):
    """Remove only numerical extraction artifacts, recording tolerance and changes.

    Marching cubes can duplicate vertices and emit collapsed triangles when a
    level passes through grid nodes. This cleanup is exclusive to generated
    geometry: no source repair, winding correction, or hole filling is performed.
    """
    extent = float(np.ptp(vertices, axis=0).max())
    # Use a scale above extraction roundoff before testing collapsed faces. A
    # smaller merge radius can leave open seams when near-zero slivers are removed.
    epsilon = extent * 1e-10
    cleaned, _, mapping, remapped = igl.remove_duplicate_vertices(vertices, faces, epsilon)
    displacement = float(np.linalg.norm(vertices - cleaned[mapping], axis=1).max())
    triangles = cleaned[remapped]
    area_limit = 64 * np.finfo(float).eps * extent**2
    area = np.linalg.norm(np.cross(triangles[:, 1] - triangles[:, 0],
                                   triangles[:, 2] - triangles[:, 0]), axis=1)
    kept = remapped[area > area_limit]

    # Compact unused indices after removing collapsed triangles, preserving winding.
    used, inverse = np.unique(kept, return_inverse=True)
    details = {'merged_vertices': len(vertices) - len(cleaned),
               'removed_degenerate_triangles': len(faces) - len(kept),
               'removed_unused_vertices': len(cleaned) - len(used),
               'merge_tolerance_m': epsilon, 'max_merge_displacement_m': displacement,
               'double_area_threshold_m2': area_limit}
    return cleaned[used], inverse.reshape(-1, 3), details


def euler_characteristic(vertices, faces):
    """V-E+F helps detect lost handles; component count is checked separately."""
    edges = np.vstack((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
    return int(len(vertices) - len(np.unique(np.sort(edges, axis=1), axis=0)) + len(faces))


def error_summary(distances, inset):
    """Signed-distance errors in metres, including interior placement counts."""
    errors = np.abs(distances + inset)
    return {'count': len(distances), 'signed_distance_min_m': float(distances.min()),
            'signed_distance_max_m': float(distances.max()),
            'not_strictly_inside_count': int((distances >= 0).sum()),
            'absolute_error_min_m': float(errors.min()),
            'absolute_error_mean_m': float(errors.mean()),
            'absolute_error_p95_m': float(np.percentile(errors, 95)),
            'absolute_error_max_m': float(errors.max())}


def measure_offset(vertices, faces, physical_vertices, physical_faces, inset, count, seed):
    """Check vertices, every triangle centroid, and independent area-weighted probes.

    Distances are queried against the physical mesh, not the extraction grid.
    Finite surface probes estimate error; they are not a whole-surface bound.
    """
    probe_seed = seed & 0x7FFFFFFF  # libigl's random-point wrapper takes a signed int.
    _, _, probes = igl.random_points_on_mesh(count, vertices, faces, seed=probe_seed)
    centroids = vertices[faces].mean(axis=1)
    queries = np.vstack((vertices, centroids, probes))
    distances = igl.signed_distance(queries, physical_vertices, physical_faces, SIGN)[0]
    if not np.isfinite(distances).all():
        raise ValueError('Offset verification produced nonfinite signed distances')

    # Keep per-vertex errors for the preview; aggregate each independent population.
    ends = [0, len(vertices), len(vertices) + len(faces), len(queries)]
    measurements = {name: error_summary(distances[a:b], inset) for name, a, b in
                    zip(('vertices', 'triangle_centroids', 'random_surface_probes'), ends, ends[1:])}
    measurements['all_queries'] = error_summary(distances, inset)
    measurements['probe_seed'] = probe_seed
    errors = {'vertices': np.abs(distances[:ends[1]] + inset),
              'triangle_centroids': np.abs(distances[ends[1]:ends[2]] + inset)}
    return errors, measurements


def create_inset(physical_vertices, physical_faces, inspection, request):
    """Return generated geometry, surface error arrays, and an acceptance report.

    Failed geometry/accuracy results remain diagnostic artifacts. A failed source
    is rejected before extraction. The physical mesh is never changed or recentered.
    """
    if not inspection['solid_checks_passed']:
        raise ValueError('Inset requires a physical mesh passing all solid checks')
    if 'offset' not in request.settings:
        raise ValueError('Inset requires an explicit offset settings block')
    settings = request.settings['offset']
    inset = request.settings['inward_offset_m']
    report = {'stage': 'inset_only', 'inset_checks_passed': False, 'status': 'failed',
              'coordinate_units': 'm', 'frame': 'physical_body_com', 'up_axis': 'y',
              'inward_offset_m': inset, 'offset_settings': settings,
              'method': 'libigl.offset_surface / marching cubes',
              'sign_method': 'pseudonormal; negative inside', 'issues': [], 'warnings': [],
              'sampling_status': 'not_generated'}
    empty = np.empty((0, 3))
    empty_errors = {'vertices': np.empty(0), 'triangle_centroids': np.empty(0)}

    # No inscribed ball exceeds half the shortest physical bounding-box dimension.
    # Reject collapse early rather than asking the backend to construct a bad grid.
    if inset >= .5 * float(np.ptp(physical_vertices, axis=0).min()):
        report['issues'].append('Inset reaches the bounding-box thickness limit; no resolved solid remains')
        return empty, empty.astype(np.int64), empty_errors, report
    vertices, faces, grid, side, _ = igl.offset_surface(
        physical_vertices, physical_faces, -inset, settings['grid_resolution'], SIGN)
    side = np.asarray(side).ravel()
    report['grid'] = {'shape': side.tolist(), 'point_count': len(grid),
                      'spacing_m': (np.ptp(grid, axis=0) / (side - 1)).tolist()}
    del grid
    if not len(vertices) or not len(faces):
        report['issues'].append('Requested inset produced an empty surface; reduce inset or refine grid')
        return empty, empty.astype(np.int64), empty_errors, report
    if not np.isfinite(vertices).all():
        raise ValueError('Offset extractor produced nonfinite vertices')

    # Clean documented extraction artifacts, then require the resulting surface to
    # pass the same topology/intersection checks as a physical solid.
    vertices, faces, cleanup = cleanup_generated(vertices, faces)
    report['cleanup'] = cleanup
    if cleanup['max_merge_displacement_m'] > settings['error_tolerance_m']:
        report['issues'].append('Numerical cleanup displacement exceeds requested error tolerance')
    if not len(faces):
        report['issues'].append('No nondegenerate inset triangles remain after numerical cleanup')
        return empty, empty.astype(np.int64), empty_errors, report
    checks, issues = solid_checks(vertices, faces)
    report.update(checks=checks, vertices=len(vertices), triangles=len(faces),
                  bounds_m={'min': vertices.min(axis=0).tolist(), 'max': vertices.max(axis=0).tolist()})
    report['issues'].extend(issues)
    original_euler = euler_characteristic(physical_vertices, physical_faces)
    inset_euler = euler_characteristic(vertices, faces)
    allow_change = settings.get('allow_topology_change', False)
    report['topology'] = {'physical_euler': original_euler, 'inset_euler': inset_euler,
                          'changed': inset_euler != original_euler,
                          'allow_topology_change': allow_change}
    if inset_euler != original_euler:
        message = 'Inset changes surface topology (Euler characteristic differs)'
        if allow_change:
            report['warnings'].append(message + '; explicitly allowed, thin features may be lost')
        else:
            report['issues'].append(message)
    volume = float(trimesh.Trimesh(vertices, faces, process=False).volume)
    report['enclosed_inset_volume_m3'] = volume
    if not 0 < volume < inspection['physical_volume_m3']:
        report['issues'].append('Inset volume must be positive and smaller than the physical solid')

    # A closed usable mesh is required before surface-area sampling for diagnostics.
    errors = {'vertices': np.zeros(len(vertices)), 'triangle_centroids': np.zeros(len(faces))}
    if not issues:
        errors, accuracy = measure_offset(vertices, faces, physical_vertices, physical_faces,
                                           inset, settings['probe_count'], request.settings['seed'])
        report['accuracy'] = accuracy
        total = accuracy['all_queries']
        if total['not_strictly_inside_count']:
            report['issues'].append('Some verification points are not strictly inside the physical solid')
        if total['absolute_error_max_m'] > settings['error_tolerance_m']:
            report['issues'].append('Measured offset error exceeds tolerance; refine grid or inspect geometry')
    report['inset_checks_passed'] = not report['issues']
    report['status'] = 'completed' if report['inset_checks_passed'] else 'failed'
    return vertices, faces, errors, report
