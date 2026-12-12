"""Content-addressed geometry and samples with inherited physical mass properties."""
import hashlib
from dataclasses import dataclass
from importlib.metadata import version
import json
import platform
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import numpy as np
import trimesh
from .mesh_io import inspect, write_obj


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def asset_identity(request, stage):
    """Fingerprint geometry inputs, normalized settings, code, and dependencies."""
    settings = {k: v for k, v in request.settings.items() if k != 'source_mesh'}
    return {'stage': stage, 'source_sha256': sha256(request.source),
            'settings': settings, 'dependencies': {'numpy': np.__version__,
            'trimesh': trimesh.__version__, 'libigl': version('libigl'), 'scipy': version('scipy')},
            'generator_sha256': {p.name: sha256(p) for p in
                                 sorted(Path(__file__).parent.glob('*.py'))}}


def inspection_asset(request, asset_root):
    """Create or verify/reuse immutable geometry and a report for this exact input.

    The key includes source bytes, normalized settings, generator code, and geometry
    dependency versions. Absolute source paths are provenance, not cache identity.
    Preview changes also invalidate this conservative first generator fingerprint.
    """
    identity = asset_identity(request, 'mesh_inspection_v2')
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    root = Path(asset_root).resolve()
    destination = root / key
    if destination.exists():
        metadata = json.loads((destination / 'metadata.json').read_text())
        if metadata['identity'] != identity or metadata['preparation_id'] != key:
            raise ValueError(f'Cache identity mismatch: {destination}')
        for name in ('geometry.npz', 'physical_mesh.obj'):
            if sha256(destination / name) != metadata['file_sha256'][name]:
                raise ValueError(f'Cached asset was modified: {destination / name}')
        with np.load(destination / 'geometry.npz', allow_pickle=False) as arrays:
            vertices, faces = arrays['vertices'], arrays['faces']
        return vertices, faces, metadata['inspection'], destination, True

    # Build in a temporary sibling directory; incomplete work never becomes a hit.
    vertices, faces, report = inspect(request)
    root.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='.inspection-', dir=root) as temporary:
        staging = Path(temporary)
        np.savez(staging / 'geometry.npz', vertices=vertices, faces=faces)
        write_obj(staging / 'physical_mesh.obj', vertices, faces)
        metadata = {'schema_version': 1, 'stage': 'inspection_only',
                    'preparation_id': key, 'identity': identity,
                    'source_path_at_creation': str(request.source),
                    'inspection': report, 'file_sha256': {name: sha256(staging / name)
                    for name in ('geometry.npz', 'physical_mesh.obj')}}
        (staging / 'metadata.json').write_text(json.dumps(metadata, indent=2, allow_nan=False) + '\n')
        staging.rename(destination)
    return vertices, faces, report, destination, False


@dataclass
class InsetAsset:
    physical_vertices: np.ndarray
    physical_faces: np.ndarray
    vertices: np.ndarray
    faces: np.ndarray
    vertex_errors: np.ndarray
    face_errors: np.ndarray
    inspection: dict
    report: dict
    directory: Path
    reused: bool


def inset_asset(request, asset_root):
    """Cache an accepted inset or a clearly failed diagnostic, preserving its frame."""
    from .offset import create_inset

    if 'offset' not in request.settings:
        raise ValueError('Inset requires an explicit offset settings block')
    root = Path(asset_root).resolve()
    pv, pf, inspection, physical_directory, _ = inspection_asset(request, root.parent / 'inspection')
    if not inspection['solid_checks_passed']:
        raise ValueError('Inset requires a physical mesh passing all solid checks')
    identity = asset_identity(request, 'mesh_inset_v1')
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    destination = root / key

    # A failed diagnostic remains failed on reuse. All exported geometry is hashed.
    if destination.exists():
        metadata = json.loads((destination / 'metadata.json').read_text())
        if metadata['identity'] != identity or metadata['preparation_id'] != key:
            raise ValueError(f'Cache identity mismatch: {destination}')
        for name in ('geometry.npz', 'physical_mesh.obj', 'inset_mesh.obj'):
            if sha256(destination / name) != metadata['file_sha256'][name]:
                raise ValueError(f'Cached asset was modified: {destination / name}')
        with np.load(destination / 'geometry.npz', allow_pickle=False) as arrays:
            return InsetAsset(arrays['physical_vertices'], arrays['physical_faces'],
                              arrays['vertices'], arrays['faces'], arrays['vertex_errors'], arrays['face_errors'],
                              metadata['inspection'], metadata['inset'], destination, True)

    # Write to a temporary sibling before publishing any complete stage artifact.
    vertices, faces, errors, report = create_inset(pv, pf, inspection, request)
    root.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='.inset-', dir=root) as temporary:
        staging = Path(temporary)
        np.savez(staging / 'geometry.npz', physical_vertices=pv, physical_faces=pf,
                 vertices=vertices, faces=faces, vertex_errors=errors['vertices'],
                 face_errors=errors['triangle_centroids'])
        write_obj(staging / 'physical_mesh.obj', pv, pf)
        write_obj(staging / 'inset_mesh.obj', vertices, faces)
        metadata = {'schema_version': 1, 'stage': 'inset_only', 'status': report['status'],
                    'preparation_id': key, 'identity': identity, 'inspection': inspection,
                    'physical_preparation_id': physical_directory.name, 'inset': report,
                    'file_sha256': {name: sha256(staging / name) for name in
                                    ('geometry.npz', 'physical_mesh.obj', 'inset_mesh.obj')}}
        (staging / 'metadata.json').write_text(json.dumps(metadata, indent=2, allow_nan=False) + '\n')
        staging.rename(destination)
    return InsetAsset(pv, pf, vertices, faces, errors['vertices'], errors['triangle_centroids'],
                      inspection, report, destination, False)


@dataclass
class SampleAsset:
    inset: InsetAsset
    arrays: dict
    report: dict
    directory: Path
    reused: bool


def sample_asset(request, asset_root):
    """Save sample coordinates, diagnostics and geometry as one immutable asset.

    Failed quality results remain diagnostic assets and retain their failed status
    on cache reuse. Metadata carries the original physical-frame transformations.
    """
    from .sampling import create_samples

    if 'sampling' not in request.settings:
        raise ValueError('Sampling requires an explicit sampling settings block')
    root = Path(asset_root).resolve()
    inset = inset_asset(request, root.parent / 'inset')
    if not inset.report['inset_checks_passed']:
        raise ValueError('Sampling requires an accepted inset surface')
    identity = asset_identity(request, 'mesh_samples_v1')
    identity['sampling_runtime'] = {'platform': sys.platform, 'machine': platform.machine(),
                                    'libc': list(platform.libc_ver()), 'python': sys.version}
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    destination = root / key
    names = ('samples.npz', 'samples.csv', 'physical_mesh.obj', 'inset_mesh.obj')

    # Hash exported arrays and CSV as well as the reusable meshes before reuse.
    if destination.exists():
        metadata = json.loads((destination / 'metadata.json').read_text())
        if metadata['identity'] != identity or metadata['preparation_id'] != key:
            raise ValueError(f'Cache identity mismatch: {destination}')
        for name in names:
            if sha256(destination / name) != metadata['file_sha256'][name]:
                raise ValueError(f'Cached asset was modified: {destination / name}')
        with np.load(destination / 'samples.npz', allow_pickle=False) as arrays:
            data = {name: arrays[name] for name in arrays.files}
        return SampleAsset(inset, data, metadata['sampling'], destination, True)

    arrays, report = create_samples(inset, request)
    root.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix='.samples-', dir=root) as temporary:
        staging = Path(temporary)
        np.savez(staging / 'samples.npz', **arrays)
        points = arrays['positions']
        np.savetxt(staging / 'samples.csv', np.column_stack((np.arange(len(points)), points)),
                   delimiter=',', header='sample_id,x_m,y_m,z_m', comments='',
                   fmt=['%d', '%.17g', '%.17g', '%.17g'])
        write_obj(staging / 'physical_mesh.obj', inset.physical_vertices, inset.physical_faces)
        write_obj(staging / 'inset_mesh.obj', inset.vertices, inset.faces)

        # Preserve physical reference properties independently of fluid sampling.
        # The simulator scales these by material density and builds its separate
        # collision proxy; neither operation changes this immutable export.
        metadata = {'schema_version': 1, 'stage': 'boundary_samples', 'status': report['status'],
                    'preparation_id': key, 'identity': identity, 'sampling': report,
                    'source_path_at_creation': str(request.source),
                    'inset_preparation_id': inset.directory.name,
                    'inspection': inset.inspection, 'inset': inset.report,
                    'file_sha256': {name: sha256(staging / name) for name in names}}
        (staging / 'metadata.json').write_text(json.dumps(metadata, indent=2, allow_nan=False) + '\n')
        staging.rename(destination)
    return SampleAsset(inset, arrays, report, destination, False)
