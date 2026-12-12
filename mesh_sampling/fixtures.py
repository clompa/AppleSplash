"""Generate small project-owned meshes with known dimensions and no external license."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import trimesh
from .mesh_io import write_obj


def validation_examples():
    """Known failures: an open box, a crossed surface, and a pinched vertex.

    The pinched sphere identifies two distant vertices by index. All edges still
    have two incident faces and the surface stays edge-connected, but its vertex
    neighborhood has two separate rings. No geometric repair is applied.
    """
    box = trimesh.creation.box(extents=[100., 60., 80.])
    open_box = trimesh.Trimesh(box.vertices, box.faces[:-1], process=False)
    sphere = trimesh.creation.icosphere(subdivisions=1, radius=50.)
    crossed = sphere.copy()
    crossed.vertices[0] *= -1.4

    # Compact only the deliberately removed index in this fixture construction.
    opposite = int(np.argmax(np.linalg.norm(sphere.vertices - sphere.vertices[0], axis=1)))
    faces = sphere.faces.copy()
    faces[faces == opposite] = 0
    used = np.unique(faces)
    mapping = np.full(len(sphere.vertices), -1)
    mapping[used] = np.arange(len(used))
    pinched = trimesh.Trimesh(sphere.vertices[used], mapping[faces], process=False)
    return {'open_box': open_box, 'crossed_sphere': crossed, 'pinched_sphere': pinched}


def concave_prism():
    """An L-shaped prism in millimetres with a known rectangular recess."""
    polygon = np.array([[0,0], [100,0], [100,40], [40,40], [40,100], [0,100]], float)
    bottom = np.column_stack((polygon[:, 0], np.zeros(6), polygon[:, 1]))
    top = bottom + [0, 60, 0]
    caps = np.array([[0,1,3], [1,2,3], [0,3,5], [3,4,5]])
    faces = [*caps, *(caps[:, ::-1] + 6)]

    # The polygon winds clockwise when viewed from above (+y), giving the bottom
    # an outward -y normal. Opposite caps and the six side quads close the solid.
    for a in range(6):
        b = (a + 1) % 6
        faces.extend(([a, b + 6, b], [a, a + 6, b + 6]))
    return trimesh.Trimesh(np.vstack((bottom, top)), np.array(faces), process=False)


def generate(root):
    """Write millimetre fixtures; never overwrite differing existing source files."""
    root = Path(root).resolve()
    shapes = {'box': trimesh.creation.box(extents=[100., 60., 80.]),
              'sphere': trimesh.creation.icosphere(subdivisions=2, radius=50.)}
    shapes.update(validation_examples())
    shapes['concave_prism'] = concave_prism()
    shapes['thin_box'] = trimesh.creation.box(extents=[100., 2., 80.])
    rotations = {'box': [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                 'sphere': [[1, 0, 0], [0, 0, 1], [0, -1, 0]]}
    for name, mesh in shapes.items():
        # A translated source catches accidental use of the source origin as COM.
        mesh.apply_translation([120., -35., 20.])
        request = {'request_version': 1, 'source_mesh': f'{name}.obj',
                   'source_unit_m': .001, 'source_to_y_up_rotation': rotations.get(name, rotations['box']),
                   'target_spacing_m': .005, 'inward_offset_m': .002, 'seed': 0}
        inset_request = {**request, 'offset': {'grid_resolution': 64,
                         'error_tolerance_m': .001, 'probe_count': 4096}}
        sampling_request = {**inset_request, 'sampling': {'coverage_tolerance_m': .00625,
                                                        'probe_count': 4096}}
        destination = root / name
        destination.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory() as temporary:
            path = Path(temporary) / f'{name}.obj'
            write_obj(path, mesh.vertices, mesh.faces)
            contents = {path.name: path.read_bytes(),
                        'request.json': (json.dumps(request, indent=2) + '\n').encode(),
                        'inset_request.json': (json.dumps(inset_request, indent=2) + '\n').encode(),
                        'sampling_request.json': (json.dumps(sampling_request, indent=2) + '\n').encode()}
        for filename, data in contents.items():
            target = destination / filename
            if target.exists() and target.read_bytes() != data:
                raise ValueError(f'Refusing to overwrite different fixture: {target}')
            if not target.exists():
                target.write_bytes(data)
    return root
