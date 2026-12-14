"""Portable physical mesh snapshots and recorded rigid poses for offline rendering."""
import hashlib
import json
from pathlib import Path
import shutil
import numpy as np

if __package__:
    from .reconstruction import read_obj
    from .appearance import find_appearance, export_appearance
else:
    from reconstruction import read_obj
    from appearance import find_appearance, export_appearance


def local_file(root, name):
    """Require a file inside a recording or exported sequence, including symlinks."""
    root = Path(root).resolve()
    path = (root / name).resolve()
    if not path.is_relative_to(root) or not path.is_file():
        raise ValueError(f'Missing or out-of-directory file: {name}')
    return path


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pose_arrays(position, orientation):
    """Body-local -> simulation-world pose; recorder quaternions are [w,x,y,z]."""
    position, q = np.asarray(position, dtype=float), np.asarray(orientation, dtype=float)
    if (position.shape != (3,) or q.shape != (4,) or
            not np.isfinite(position).all() or not np.isfinite(q).all() or
            abs(np.linalg.norm(q) - 1) > 1e-8):
        raise ValueError('Rigid pose needs a finite position and unit [w,x,y,z] quaternion')
    w, x, y, z = q / np.linalg.norm(q)
    rotation = np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)],
                         [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                         [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])
    return position, rotation


def recorded_objects(records, source_frame, actual_time, config):
    """Validate copied mesh assets and matching body states before reconstruction.

    Native-3D mesh objects use the saved physical COM mesh, never the inset or
    boundary samples. The recorder's per-frame body JSON is authoritative even
    for static bodies. Other primitive object types need explicit future support.
    """
    objects = config['scene'].get('objects', [])
    if not objects:
        return [], {}
    metadata = local_file(records, 'metadata.json')
    pattern = json.loads(metadata.read_text())['body_frame_pattern']
    number = source_frame.stem.removeprefix('frame_')
    if not number.isdigit() or pattern.count('NNNNNN') != 1:
        raise ValueError('Unsupported recorded body-frame naming convention')
    body_path = local_file(records, pattern.replace('NNNNNN', number))
    body_frame = json.loads(body_path.read_text())
    if not np.isfinite(body_frame['time']) or abs(body_frame['time'] - actual_time) > 1e-9:
        raise ValueError('Rigid poses and fluid frame have different saved times')
    bodies = {body['id']: body for body in body_frame['bodies']}
    if len(bodies) != len(body_frame['bodies']):
        raise ValueError('Duplicate recorded body IDs')
    ids = [obj['id'] for obj in objects]
    if len(set(ids)) != len(ids):
        raise ValueError('Duplicate configured object IDs')
    hashes = {'record_metadata': sha256(metadata), 'body_frame': sha256(body_path)}
    result = []
    for index, obj in enumerate(objects):
        if obj['shape'] != 'mesh':
            raise ValueError('Rendering currently requires recorded physical mesh assets for objects')
        asset_path = local_file(records, obj['asset'])
        asset = json.loads(asset_path.read_text())
        inspection = asset['inspection']
        if (not inspection['solid_checks_passed'] or inspection['frame'] != 'body_com' or
                inspection['coordinate_units'] != 'm' or inspection['up_axis'] != 'y'):
            raise ValueError('Rigid asset must be a validated physical COM mesh in metres, y up')
        physical = local_file(asset_path.parent, 'physical_mesh.obj')
        physical_hash = sha256(physical)
        if physical_hash != asset['file_sha256']['physical_mesh.obj']:
            raise ValueError('Recorded physical mesh hash differs from its asset metadata')
        body = bodies[obj['id']]
        pose_arrays(body['position'], body['orientation'])
        # Read geometry now so malformed inputs fail before starting Splashsurf.
        read_obj(physical)
        hashes[f'object_{index}_asset_metadata'] = sha256(asset_path)
        hashes[f'object_{index}_physical_mesh'] = physical_hash
        result.append({'id': obj['id'], 'motion': obj['motion'], 'source_mesh': str(physical),
                       'mesh_sha256': physical_hash, 'position_m': body['position'],
                       'orientation_wxyz': body['orientation']})
        appearance = find_appearance(asset.get('identity', {}).get('source_sha256'))
        if appearance:
            result[-1]['appearance'] = appearance
            result[-1]['source_to_body'] = inspection['source_to_inspection_transform']
            hashes[f'object_{index}_appearance_profile'] = appearance['profile_sha256']
    return result, hashes


def export_objects(objects, out):
    """Copy original physical meshes, preserving COM coordinates and topology."""
    exported = []
    for index, obj in enumerate(objects):
        mesh = Path('objects') / f'object_{index:03d}.obj'
        (out / mesh).parent.mkdir(exist_ok=True)
        shutil.copyfile(obj['source_mesh'], out / mesh)
        exported.append({k: v for k, v in obj.items() if k != 'source_mesh'} | {'mesh': str(mesh)})
        if 'appearance' in obj:
            exported[-1]['appearance'] = export_appearance(obj['appearance'], out, index)
    return exported


def world_meshes(root, objects):
    """Load portable physical meshes and apply their body-to-world poses once."""
    result = []
    ids = set()
    for obj in objects:
        if obj['id'] in ids:
            raise ValueError('Duplicate object IDs in exported frame')
        ids.add(obj['id'])
        path = local_file(root, obj['mesh'])
        if sha256(path) != obj['mesh_sha256']:
            raise ValueError('Exported rigid mesh hash mismatch')
        vertices, faces = read_obj(path)
        position, rotation = pose_arrays(obj['position_m'], obj['orientation_wxyz'])
        result.append((obj['id'], vertices @ rotation.T + position, faces))
    return result
