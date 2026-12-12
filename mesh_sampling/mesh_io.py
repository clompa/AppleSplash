"""Triangle OBJ geometry, explicit transforms, and conservative solid inspection."""
from io import StringIO
import numpy as np
import trimesh
from .validation import solid_checks
from .mass_properties import compute_mass_properties


def load_obj(path):
    """Load positions and triangle connectivity, ignoring materials and UV seams.

    Preserve vertex indices and winding. Removing texture references in memory
    avoids UV-driven vertex splits; the source OBJ and its textures stay untouched.
    Polygon triangulation and automatic mesh repair are deliberately disabled.
    """
    geometry = []
    vertex_count = 0
    largest_index = 0
    for number, line in enumerate(path.read_text().splitlines(), 1):
        parts = line.split('#', 1)[0].split()
        if not parts:
            continue
        if parts[0] == 'v':
            if len(parts) != 4:
                raise ValueError(f'OBJ line {number}: expected vertex x y z')
            geometry.append(' '.join(parts))
            vertex_count += 1
        elif parts[0] == 'f':
            if len(parts) != 4:
                raise ValueError(f'OBJ line {number}: triangle faces required; triangulate explicitly')
            indices = [int(p.split('/')[0]) for p in parts[1:]]
            if any(i == 0 or i < -vertex_count for i in indices):
                raise ValueError(f'OBJ line {number}: invalid vertex index')
            # Resolve relative indices at the face's position in the file.
            indices = [i if i > 0 else vertex_count + i + 1 for i in indices]
            largest_index = max(largest_index, *indices)
            geometry.append('f ' + ' '.join(str(i) for i in indices))
        elif parts[0] in ('l', 'p', 'curv', 'surf'):
            raise ValueError(f'OBJ line {number}: unsupported geometry {parts[0]}')
    if largest_index > vertex_count:
        raise ValueError('OBJ face index lies outside the vertex array')

    # Trimesh handles OBJ indexing, including negative indices, without processing.
    loaded = trimesh.exchange.obj.load_obj(StringIO('\n'.join(geometry)),
                                           maintain_order=True, skip_materials=True)
    meshes = loaded.get('geometry', {})
    if len(meshes) != 1:
        raise ValueError('OBJ must contain one triangle geometry')
    loaded = next(iter(meshes.values()))
    if 'vertices' not in loaded or 'faces' not in loaded:
        raise ValueError('OBJ must contain vertices and triangle faces')
    vertices = np.asarray(loaded['vertices'], dtype=float)
    faces = np.asarray(loaded['faces'], dtype=np.int64)
    if (vertices.ndim != 2 or vertices.shape[1] != 3 or not len(vertices) or
            not np.isfinite(vertices).all() or faces.ndim != 2 or
            faces.shape[1] != 3 or not len(faces)):
        raise ValueError('OBJ needs nonempty finite vertices and triangle faces')
    if faces.min() < 0 or faces.max() >= len(vertices):
        raise ValueError('OBJ face index lies outside the vertex array')
    return vertices, faces


def inspect(request):
    """Return display vertices, faces, and report; center only after solid checks.

    An inspectable open or reversed mesh is returned with issues and no trusted
    center of mass. Numerical checks are not an exact-arithmetic solid certification.
    """
    source, faces = load_obj(request.source)
    settings = request.settings
    scale = settings['source_unit_m']
    rotation = np.asarray(settings['source_to_y_up_rotation'])
    vertices = scale * (source @ rotation.T)
    if not np.isfinite(vertices).all():
        raise ValueError('Unit conversion produced nonfinite coordinates')
    checks, issues = solid_checks(vertices, faces)
    basic_passed = checks['basic_topology_checks_passed']

    # Translate near zero before volume integration to reduce cancellation for
    # models authored far from the origin. Surface vertex mean is only a reference.
    reference = vertices.mean(axis=0)
    solid = trimesh.Trimesh(vertices=vertices - reference, faces=faces, process=False)
    signed_volume = float(solid.volume)
    volume_floor = float(np.ptp(vertices, axis=0).max())**3 * 1e-12
    if not np.isfinite(signed_volume) or signed_volume <= volume_floor:
        message = 'Enclosed signed volume must be positive and non-negligible; check winding'
        issues.append(message)
        basic_passed = False
    center = None
    mass_properties = None
    if not issues:
        center = np.asarray(solid.center_mass) + reference
        if not np.isfinite(center).all():
            issues.append('Center of mass is nonfinite')
            center = None
        else:
            try:
                mass_properties = compute_mass_properties(vertices - center, faces)
                signed_volume = mass_properties['volume_m3']
            except ValueError as error:
                issues.append(str(error))
                center = None

    # Record one homogeneous transform and inverse for all later representations.
    transform = np.eye(4)
    transform[:3, :3] = scale * rotation
    if center is not None:
        transform[:3, 3] = -center
        vertices = vertices - center
    report = {'status': 'inspected', 'coordinate_units': 'm', 'up_axis': 'y',
              'frame': 'body_com' if center is not None else 'scaled_y_up_uncentered',
              'vertices': len(vertices), 'triangles': len(faces),
              'dimensions_m': np.ptp(vertices, axis=0).tolist(),
              'bounds_m': {'min': vertices.min(axis=0).tolist(),
                           'max': vertices.max(axis=0).tolist()},
              'basic_solid_checks_passed': basic_passed,
              'solid_checks_passed': not issues, 'checks': checks, 'issues': issues,
              'signed_volume_diagnostic_m3': signed_volume,
              'physical_volume_m3': signed_volume if not issues else None,
              'mass_properties': mass_properties,
              'source_com_in_scaled_y_up_m': None if center is None else center.tolist(),
              'source_to_inspection_transform': transform.tolist(),
              'inspection_to_source_transform': np.linalg.inv(transform).tolist(),
              'sampling_status': 'not_generated'}
    return vertices, faces, report


def write_obj(path, vertices, faces):
    """Write geometry only, with enough digits to round-trip double coordinates."""
    with path.open('w') as stream:
        stream.write('# Geometry only; units and frame recorded in metadata.json\n')
        np.savetxt(stream, vertices, fmt='v %.17g %.17g %.17g')
        np.savetxt(stream, faces + 1, fmt='f %d %d %d')
