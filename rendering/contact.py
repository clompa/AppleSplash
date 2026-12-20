"""Optional offline liquid/solid contact fit, preserving raw Splashsurf meshes.

Cached sequence: python rendering/contact.py SEQUENCE --out NEW --profile JSON
Lengths are metres. Negative clearance gives a small deliberate visual overlap.
"""
from dataclasses import asdict, dataclass
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil

import numpy as np

if __package__:
    from .reconstruction import read_obj, mesh_statistics
    from .rigid_objects import world_meshes, local_file
    from .rendering_pipeline import write_sequence
    from .mesh_viewer import load_sequence
else:
    from reconstruction import read_obj, mesh_statistics
    from rigid_objects import world_meshes, local_file
    from rendering_pipeline import write_sequence
    from mesh_viewer import load_sequence


@dataclass(frozen=True)
class ContactSettings:
    clearance_m: float = -.0001
    fit_distance_m: float = .003
    fade_distance_m: float = .005

    def validate(self):
        if not all(math.isfinite(x) for x in asdict(self).values()):
            raise ValueError('Contact lengths must be finite')
        if not 0 < self.fit_distance_m < self.fade_distance_m:
            raise ValueError('Need 0 < fit distance < fade distance')
        if abs(self.clearance_m) >= self.fit_distance_m:
            raise ValueError('Absolute contact clearance must be smaller than fit distance')


def smoothstep(x):
    x = np.clip(x, 0, 1)
    return x*x*(3-2*x)


def fit_contact(vertices, faces, solids, settings):
    """Fit thin apple-facing cavity regions; return new vertices and diagnostics.

    No temporal history: output depends only on this frame and its recorded pose.
    Distance/facing weights fade smoothly. This is visual preparation, not fluid
    simulation or an air model, and cannot distinguish every legitimate air film.
    """
    import igl
    settings.validate()
    original = np.asarray(vertices, dtype=float)
    result = original.copy()
    records = []
    for name, solid_vertices, solid_faces in solids:
        start = result.copy()
        d, _, closest, _ = igl.signed_distance(
            start, solid_vertices, solid_faces, igl.SIGNED_DISTANCE_TYPE_PSEUDONORMAL)
        valid_query = np.isfinite(d) & (abs(d)>1e-14) & np.isfinite(closest).all(axis=1)
        outward = np.zeros_like(start)
        outward[valid_query] = (start[valid_query]-closest[valid_query])/d[valid_query,None]
        normals = igl.per_vertex_normals(start, faces)
        valid_normals = np.isfinite(normals).all(axis=1)
        eligible = valid_query & valid_normals & (d>settings.clearance_m) & (d<settings.fade_distance_m)
        facing = np.einsum('ij,ij->i', normals[eligible], outward[eligible])
        # Suppress outward free surfaces and fade the cavity boundary smoothly.
        angular = smoothstep((-.35-facing)/.45)
        weight = smoothstep((settings.fade_distance_m-d[eligible])/
                            (settings.fade_distance_m-settings.fit_distance_m))*angular
        shift = np.zeros_like(start)
        shift[eligible] = (weight*(d[eligible]-settings.clearance_m))[:,None]*outward[eligible]
        before = np.cross(start[faces[:, 1]]-start[faces[:, 0]],
                          start[faces[:, 2]]-start[faces[:, 0]])
        valid_faces = np.linalg.norm(before,axis=1)>0
        scale = np.ones(len(start))
        limited = set()
        for _ in range(32):
            result = start-scale[:, None]*shift
            after = np.cross(result[faces[:, 1]]-result[faces[:, 0]],
                             result[faces[:, 2]]-result[faces[:, 0]])
            bad = valid_faces & (np.einsum('ij,ij->i', before, after) <= 0)
            if not bad.any():
                break
            indices = np.unique(faces[bad])
            scale[indices] *= .5
            limited.update(indices.tolist())
        else:
            raise ValueError(f'Contact fit for {name} could not avoid flipped/degenerate faces')
        if not np.isfinite(result).all():
            raise ValueError('Nonfinite contact geometry')
        if not np.array_equal(result[d >= settings.fade_distance_m],
                              start[d >= settings.fade_distance_m]):
            raise ValueError('Contact fit changed vertices outside its distance band')
        displacement = np.linalg.norm(result-start, axis=1)
        records.append(dict(id=name, changed_vertices=int((displacement > 1e-12).sum()),
                            max_displacement_m=float(displacement.max()),
                            limited_vertices=len(limited), flipped_faces=0,
                            skipped_invalid_normal_vertices=int((~valid_normals).sum()),
                            skipped_invalid_distance_vertices=int((~valid_query).sum()),
                            original_zero_area_faces=int((~valid_faces).sum()),
                            vertices_beyond_fade_distance_unchanged=True))
    return result, records


def correct_frame(root, settings):
    """Add water_contact.obj in a derived frame, preserving water.obj and provenance."""
    settings.validate()
    root = Path(root)
    manifest = json.loads((root/'manifest.json').read_text())
    if manifest['preparation']['mode'] != 'native_3d':
        raise ValueError('Contact correction requires native 3D geometry')
    if 'contact_correction' in manifest:
        raise ValueError('Frame already has a contact correction; start from its raw cache')
    source = local_file(root, 'water.obj')
    out = root/'water_contact.obj'
    if out.exists():
        raise FileExistsError(out)
    v, f = read_obj(source)
    solids = world_meshes(root, manifest.get('objects', []))
    adjusted, bodies = fit_contact(v, f, solids, settings)
    with out.open('x') as stream:
        np.savetxt(stream, adjusted, fmt='v %.17g %.17g %.17g')
        np.savetxt(stream, f+1, fmt='f %d %d %d')
    raw_stats, stats = manifest['reconstruction']['mesh'], mesh_statistics(out)
    if stats['boundary_edges'] or stats['nonmanifold_edges']:
        raise ValueError('Contact mesh has boundary/nonmanifold edges; inspect raw mesh')
    volume = raw_stats['signed_volume_m3']
    metadata = dict(settings=asdict(settings), bodies=bodies, original_mesh='water.obj',
                    source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                    output_sha256=hashlib.sha256(out.read_bytes()).hexdigest(), mesh=stats,
                    volume_change_percent=(stats['signed_volume_m3']/volume-1)*100 if volume else None,
                    algorithm_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    limitations='Local visual fit; no air model, global intersection certificate or temporal smoothing')
    manifest.update(render_mesh=out.name, contact_correction=metadata)
    write_sequence(root/'manifest.json', manifest)
    return manifest


def correct_sequence(root, settings, *, resume=False):
    """Correct a newly created/copied cache in place; retain both original and fitted meshes."""
    settings.validate()
    root = Path(root)
    if resume:
        sequence=json.loads((root/'sequence.json').read_text())
        if sequence['status'] not in ('failed','contact_fitting'):
            raise ValueError('Resume requires a failed or interrupted contact fit')
        if sequence.get('contact_correction',{}).get('settings')!=asdict(settings):
            raise ValueError('Resume profile must match the original contact settings')
    else:
        sequence, _ = load_sequence(root)
        if 'contact_correction' in sequence:
            raise ValueError('Sequence already corrected; start from its raw cache')
        sequence['contact_correction']=dict(settings=asdict(settings))
    sequence['status']='contact_fitting'
    sequence.pop('error',None)
    write_sequence(root/'sequence.json', sequence)
    try:
        for index, frame in enumerate(sequence['frames']):
            original_mesh=frame.get('original_mesh',frame['mesh'])
            directory = local_file(root, original_mesh).parent
            manifest=json.loads((directory/'manifest.json').read_text())
            existing=manifest.get('contact_correction')
            if resume and existing:
                if existing['settings']!=asdict(settings):
                    raise ValueError('Completed frame profile differs from resume settings')
                for name,key in [('water.obj','source_sha256'),('water_contact.obj','output_sha256')]:
                    if hashlib.sha256((directory/name).read_bytes()).hexdigest()!=existing[key]:
                        raise ValueError('Completed frame changed before resume: '+str(directory/name))
            else:
                partial=directory/'water_contact.obj'
                if resume and partial.exists():
                    partial.unlink()
                manifest = correct_frame(directory, settings)
            stats = manifest['contact_correction']['mesh']
            frame.update(original_mesh=original_mesh,
                         mesh=str((directory/'water_contact.obj').relative_to(root)),
                         statistics=stats, contact_correction=manifest['contact_correction'])
            represented = manifest.get('represented_fluid_volume_m3')
            if represented:
                frame['mesh_volume_ratio'] = abs(stats['signed_volume_m3'])/represented
            sequence['contact_correction']['completed_frames'] = index+1
            write_sequence(root/'sequence.json', sequence)
            print(f'Contact {index+1}/{len(sequence["frames"])}: t={frame["time_s"]:.6f}', flush=True)
        sequence['status'] = 'completed'
    except Exception as error:
        sequence.update(status='failed', error=str(error))
        raise
    finally:
        write_sequence(root/'sequence.json', sequence)
    return sequence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sequence', type=Path)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--profile', type=Path, required=True)
    parser.add_argument('--resume', action='store_true', help='Continue a failed/interrupted derived contact cache in place')
    args = parser.parse_args()
    settings = ContactSettings(**json.loads(args.profile.read_text()))
    settings.validate()
    source=args.sequence.resolve()
    if args.resume:
        if args.out is not None:
            parser.error('--resume uses the existing derived cache; omit --out')
        correct_sequence(source,settings,resume=True)
        return
    if args.out is None:
        parser.error('--out is required unless --resume is used')
    out=args.out.resolve()
    load_sequence(source)
    if out.is_relative_to(source) or source.is_relative_to(out):
        parser.error('Contact output must be separate from the original cache')
    # Copies keep the derived sequence portable, including UVs/textures and poses.
    shutil.copytree(source, out)
    correct_sequence(out, settings)


if __name__ == '__main__':
    main()
