"""Finite 3D positions -> Splashsurf CLI -> OBJ. All public lengths are metres."""
from dataclasses import asdict, dataclass
from pathlib import Path
import math
import shutil
import subprocess
import sys
import numpy as np


@dataclass(frozen=True)
class ReconstructionSettings:
    particle_radius_m: float
    smoothing_length_m: float
    cube_size_m: float
    surface_threshold: float = .6
    mesh_smoothing_iters: int = 0

    def validate(self):
        for name in ('particle_radius_m', 'smoothing_length_m', 'cube_size_m', 'surface_threshold'):
            v = getattr(self, name)
            if not math.isfinite(v) or v <= 0:
                raise ValueError(f'{name} must be finite and positive')
        if type(self.mesh_smoothing_iters) is not int or self.mesh_smoothing_iters < 0:
            raise ValueError('mesh_smoothing_iters must be a nonnegative integer')


def executable_path(executable=None):
    candidate = executable or str(Path(sys.executable).with_name('pysplashsurf'))
    resolved = shutil.which(candidate)
    if not resolved:
        raise RuntimeError('Splashsurf CLI missing. Run uv sync --locked --extra rendering, '
                           'or supply --splashsurf /path/to/splashsurf')
    return str(Path(resolved).resolve())


def read_obj(path):
    """Read the triangle OBJ files produced by our Splashsurf wrapper."""
    # Only positions and triangle indices are needed; ignore exported normals.
    vertices, faces = [], []
    with Path(path).open() as stream:
        for line in stream:
            parts = line.split()
            if not parts:
                continue
            if parts[0] == 'v':
                vertices.append([float(x) for x in parts[1:4]])
            elif parts[0] == 'f':
                if len(parts) != 4:
                    raise ValueError('Expected triangle faces from Splashsurf')
                faces.append([int(x.split('/')[0]) - 1 for x in parts[1:]])
    v, f = np.asarray(vertices), np.asarray(faces, dtype=int)
    if v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all() or not len(f):
        raise ValueError('Reconstruction produced an empty or nonfinite mesh')
    if f.min() < 0 or f.max() >= len(v):
        raise ValueError('Invalid OBJ face indices')
    return v, f


def mesh_statistics(path):
    """Measure bounds, edge incidence and signed volume for a triangle mesh."""
    # Edge incidence detects holes/nonmanifold edges; volume is a visual diagnostic.
    v, f = read_obj(path)
    edges = np.concatenate((f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]))
    _, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    # Shift near the origin to reduce cancellation in the signed-volume sum.
    tri = (v - v.mean(axis=0))[f]
    signed_volume = np.einsum('ij,ij->i', tri[:, 0], np.cross(tri[:, 1], tri[:, 2])).sum() / 6
    return {'vertices': len(v), 'triangles': len(f),
            'bounds_m': {'min': v.min(axis=0).tolist(), 'max': v.max(axis=0).tolist()},
            'boundary_edges': int((counts == 1).sum()),
            'nonmanifold_edges': int((counts > 2).sum()),
            'signed_volume_m3': float(signed_volume)}


def reconstruct(positions, settings: ReconstructionSettings, output_directory, *, executable=None):
    """Create a NEW directory; preserve particles/log/failure status for inspection.

    Accepts no 2D/experiment metadata. Exports VTK and invokes the same CLI exposed
    by the pinned pysplashsurf package. CLI relative lengths are converted here.
    """
    import json
    xyz = np.asarray(positions, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3 or not len(xyz) or not np.isfinite(xyz).all():
        raise ValueError('Reconstruction requires nonempty finite (N, 3) positions')
    settings.validate()
    tool = executable_path(executable)
    version = subprocess.run([tool, '--version'], check=True, capture_output=True, text=True).stdout.strip()
    out = Path(output_directory).resolve()
    out.mkdir(parents=True, exist_ok=False)
    manifest = {'status': 'running', 'tool': tool, 'tool_version': version,
                'positions': len(xyz), 'settings': asdict(settings)}
    try:
        with (out / 'particles.vtk').open('x') as f:
            f.write('# vtk DataFile Version 4.2\nPrepared fluid particles [m]\nASCII\nDATASET UNSTRUCTURED_GRID\n')
            f.write(f'POINTS {len(xyz)} double\n')
            np.savetxt(f, xyz, fmt='%.17g')
            f.write('CELLS 0 0\nCELL_TYPES 0\n')
        command = [tool, 'reconstruct', str(out / 'particles.vtk'),
                   '--output-file', str(out / 'water.obj'),
                   '--particle-radius', str(settings.particle_radius_m),
                   '--smoothing-length', str(settings.smoothing_length_m / settings.particle_radius_m),
                   '--cube-size', str(settings.cube_size_m / settings.particle_radius_m),
                   '--surface-threshold', str(settings.surface_threshold),
                   '--double-precision=on', '--normals=on', '--num-threads', '2']
        if settings.mesh_smoothing_iters:
            command += ['--mesh-smoothing-iters', str(settings.mesh_smoothing_iters),
                        '--mesh-smoothing-weights=on', '--mesh-cleanup=on']
        manifest['command'] = command
        with (out / 'splashsurf.log').open('x') as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f'Splashsurf exited {result.returncode}; see {out / "splashsurf.log"}')
        manifest['mesh'] = mesh_statistics(out / 'water.obj')
        manifest['status'] = 'completed'
    except Exception as error:
        manifest.update(status='failed', error=str(error))
        raise
    finally:
        (out / 'reconstruction.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return manifest
