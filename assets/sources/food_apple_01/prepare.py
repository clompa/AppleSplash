"""Convert this preserved Poly Haven glTF to geometry-only triangle OBJ.

Run from the worktree: uv run --locked --extra mesh-sampling python
assets/sources/food_apple_01/prepare.py
Use --convex to also generate an explicitly different convex control shape.
No downloads, scaling, or fluid simulation occur here.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import trimesh

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parents[2]))
from mesh_sampling.mesh_io import write_obj


def main():
    """Apply the scene transform and weld exact position duplicates from UV seams."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--convex', action='store_true',
                        help='Also export a convex approximation; fills dimples and stem details')
    args = parser.parse_args()
    source = ROOT / 'original/food_apple_01_1k.gltf'
    scene = trimesh.load_scene(source, process=False)
    nodes = list(scene.graph.nodes_geometry)
    if len(nodes) != 1:
        raise ValueError('This asset conversion expects exactly one geometry node')
    transform, geometry_name = scene.graph[nodes[0]]
    mesh = scene.geometry[geometry_name]
    vertices = trimesh.transform_points(mesh.vertices, transform)
    faces = np.asarray(mesh.faces)

    # glTF duplicates position indices to encode UV/normal seams. Exact welding
    # changes connectivity only: every triangle's coordinates must stay identical.
    unique, inverse = np.unique(vertices, axis=0, return_inverse=True)
    remapped = inverse[faces]
    if not np.array_equal(vertices[faces], unique[remapped]):
        raise AssertionError('Conversion changed triangle coordinates')
    derived = ROOT / 'derived'
    derived.mkdir(exist_ok=True)
    write_obj(derived / 'apple.obj', unique, remapped)
    metadata = {'source': 'original/food_apple_01_1k.gltf',
                'output': 'derived/apple.obj', 'node': nodes[0],
                'node_transform': transform.tolist(), 'units': 'metres; glTF 2.0', 'up_axis': 'y',
                'source_vertices': len(vertices), 'output_vertices': len(unique),
                'exact_duplicate_vertices_welded': len(vertices) - len(unique),
                'triangles': len(faces), 'triangle_coordinates_unchanged': True,
                'physical_dimensions_m': np.ptp(unique, axis=0).tolist(),
                'trimesh_version': trimesh.__version__,
                'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                'original_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                                    for p in sorted((ROOT / 'original').rglob('*')) if p.is_file()},
                'output_sha256': hashlib.sha256((derived / 'apple.obj').read_bytes()).hexdigest()}
    (derived / 'conversion.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(json.dumps(metadata, indent=2))
    if args.convex:
        physical = trimesh.Trimesh(unique, remapped, process=False)
        hull = physical.convex_hull
        write_obj(derived / 'apple_convex.obj', hull.vertices, hull.faces)
        approximation = {
            'source': 'derived/apple.obj', 'output': 'derived/apple_convex.obj',
            'operation': 'trimesh convex_hull; a separate approximate physical body',
            'limitations': 'Fills concavities, dimples and handle-like stem details; not the original scan',
            'vertices': len(hull.vertices), 'triangles': len(hull.faces),
            'original_volume_m3': float(physical.volume),
            'convex_volume_m3': float(hull.volume),
            'relative_volume_increase': float(hull.volume / physical.volume - 1),
            'physical_dimensions_m': np.ptp(hull.vertices, axis=0).tolist(),
            'source_sha256': metadata['output_sha256'],
            'output_sha256': hashlib.sha256((derived / 'apple_convex.obj').read_bytes()).hexdigest(),
            'script_sha256': metadata['script_sha256'],
            'trimesh_version': trimesh.__version__,
        }
        (derived / 'convex_conversion.json').write_text(json.dumps(approximation, indent=2) + '\n')
        print(json.dumps(approximation, indent=2))


if __name__ == '__main__':
    main()
