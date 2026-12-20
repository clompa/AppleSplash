"""Read-only physical diagnostics for the fixed, convex sphere-drop family.

Use the frozen physical mesh and original-COM inertia, not an ideal sphere or the
Bullet collision margin. This module measures states; it does not change them.
"""
import hashlib
import json
from pathlib import Path

import numpy as np


def file_hash(path):
    with path.open('rb') as source:
        return hashlib.file_digest(source, 'sha256').hexdigest()


def read_mesh(path):
    vertices, faces = [], []
    for line in path.read_text().splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == 'v':
            vertices.append([float(v) for v in fields[1:4]])
        elif fields[0] == 'f':
            if len(fields) != 4:
                raise ValueError('Expected the prepared triangular physical mesh')
            faces.append([int(v.split('/')[0]) - 1 for v in fields[1:]])
    return vertices, faces


def capture_physics(records, config, manifest, dataset):
    """Freeze common physical properties alongside arrays, including older exports.

    Tiny synthetic recorder fixtures may omit metadata; actual managed runs have it.
    Existing raw records and per-release arrays are never modified.
    """
    metadata_file = records / 'metadata.json'
    if not metadata_file.exists():
        return
    metadata = json.loads(metadata_file.read_text())
    bodies = [b for b in metadata['bodies'] if b['id'] == 'sphere']
    if len(bodies) != 1:
        raise ValueError('Physical diagnostics require exactly one sphere')
    body = bodies[0]
    asset_file = records / config['scene']['objects'][0]['asset']
    asset = json.loads(asset_file.read_text())
    if asset['preparation_id'] != manifest['sphere_asset_preparation_id']:
        raise ValueError('Frozen physical asset differs from the campaign')
    mesh_file = asset_file.parent / 'physical_mesh.obj'
    checksum = file_hash(mesh_file)
    if checksum != asset['file_sha256']['physical_mesh.obj']:
        raise ValueError('Frozen physical mesh checksum mismatch')
    vertices, faces = read_mesh(mesh_file)
    physical = {'schema_version': 1, 'asset_preparation_id': asset['preparation_id'],
                'mesh_sha256': checksum, 'vertices_body_m': vertices, 'faces': faces,
                'sphere_mass_kg': body['mass'], 'sphere_inertia_body_kg_m2': body['inertia'],
                'particle_mass_kg': metadata['particle_mass'],
                'gravity_m_s2': config['fluid']['gravity'],
                'tank_min_m': config['scene']['tank']['min'], 'tank_max_m': config['scene']['tank']['max']}
    destination = dataset / 'physics.json'
    if destination.exists():
        if json.loads(destination.read_text()) != physical:
            raise ValueError('Mixed physical properties in the export directory')
    else:
        temporary = dataset / '.physics.json.tmp'
        temporary.write_text(json.dumps(physical, indent=2) + '\n')
        temporary.replace(destination)
    pin = dataset / 'physics.sha256'
    checksum = file_hash(destination)
    if pin.exists() and pin.read_text().strip() != checksum:
        raise ValueError('Physical diagnostic metadata was modified')
    if not pin.exists():
        with pin.open('x') as output:
            output.write(checksum + '\n')


def rotation_matrix(quaternion):
    q = np.asarray(quaternion, dtype=np.float64)
    norm = np.linalg.norm(q)
    if not np.isfinite(norm) or norm < 1e-8:
        raise ValueError('Invalid physical quaternion')
    w, x, y, z = q / norm
    return np.array([[1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)],
                     [2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)],
                     [2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)]])


class PhysicsDiagnostics:
    def __init__(self, physical):
        if physical['schema_version'] != 1:
            raise ValueError('Unknown physical diagnostic schema')
        self.properties = physical
        self.vertices = np.asarray(physical['vertices_body_m'], dtype=np.float64)
        triangles = self.vertices[np.asarray(physical['faces'], dtype=np.int64)]
        normals = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
        lengths = np.linalg.norm(normals, axis=1)
        if (lengths < 1e-15).any():
            raise ValueError('Degenerate physical mesh face')
        normals /= lengths[:, None]
        # Convexity lets us use exact supporting planes. Orient each plane outward
        # using the vertex centroid, then verify every vertex lies behind it.
        inward = np.sum(normals * (triangles[:, 0]-self.vertices.mean(axis=0)), axis=1) < 0
        normals[inward] *= -1
        self.normals = normals
        self.offsets = np.sum(normals * triangles[:, 0], axis=1)
        if np.max(self.vertices @ normals.T-self.offsets) > 1e-9:
            raise ValueError('This diagnostic supports convex physical meshes only')

    @classmethod
    def load(cls, dataset):
        dataset = Path(dataset)
        path = dataset / 'physics.json'
        if file_hash(path) != (dataset / 'physics.sha256').read_text().strip():
            raise ValueError('Physical diagnostic metadata checksum mismatch')
        return cls(json.loads(path.read_text()))

    def measure(self, positions, velocities, sphere):
        p = self.properties
        positions = np.asarray(positions, dtype=np.float64)
        velocities = np.asarray(velocities, dtype=np.float64)
        sphere = np.asarray(sphere, dtype=np.float64)
        rotation = rotation_matrix(sphere[6:10])
        origin, gravity = np.asarray(p['tank_min_m']), np.asarray(p['gravity_m_s2'])
        particle_mass, body_mass = p['particle_mass_kg'], p['sphere_mass_kg']
        fluid_ke = .5 * particle_mass * np.sum(velocities**2)
        omega_local = sphere[10:13] @ rotation
        body_ke = (.5 * body_mass * np.sum(sphere[3:6]**2) +
                   .5 * omega_local @ np.asarray(p['sphere_inertia_body_kg_m2']) @ omega_local)
        potential = (-particle_mass * np.sum((positions-origin) @ gravity) -
                     body_mass * np.dot(sphere[:3]-origin, gravity))
        local = (positions-sphere[:3]) @ rotation
        # Most water is far from the solid: prune using its local bounding box.
        near = np.all((local >= self.vertices.min(axis=0)) & (local <= self.vertices.max(axis=0)), axis=1)
        interior_depth = np.empty(0)
        if near.any():
            interior_depth = np.min(self.offsets-local[near] @ self.normals.T, axis=1)
            interior_depth = interior_depth[interior_depth > 1e-9]
        return {'fluid_kinetic_energy_j': float(fluid_ke),
                'rigid_kinetic_energy_j': float(body_ke),
                'coupled_kinetic_energy_j': float(fluid_ke+body_ke),
                'coupled_potential_energy_j': float(potential),
                'coupled_total_energy_j': float(fluid_ke+body_ke+potential),
                'fluid_centers_inside_mesh': int(len(interior_depth)),
                'max_mesh_penetration_m': float(interior_depth.max()) if len(interior_depth) else 0.0}

    def grid_metrics(self, positions, velocities, teacher_positions, teacher_velocities):
        """Compare coarse Eulerian fields without pairing particle identities.

        A fixed 16x20x16 tank grid is smoothed with a three-cell binomial kernel.
        This is a distribution/flow diagnostic, not the DFSPH density estimator.
        """
        lower, upper = np.asarray(self.properties['tank_min_m']), np.asarray(self.properties['tank_max_m'])
        bins = [np.linspace(a, b, n+1) for a, b, n in zip(lower, upper, [16, 20, 16])]
        cell_volume = np.prod((upper-lower)/[16, 20, 16])

        def smooth(field):
            for axis in range(3):
                padding = [(0, 0)] * field.ndim
                padding[axis] = (1, 1)
                padded = np.pad(field, padding)
                low = [slice(None)] * field.ndim
                mid, high = low.copy(), low.copy()
                low[axis], mid[axis], high[axis] = slice(None, -2), slice(1, -1), slice(2, None)
                field = (padded[tuple(low)] + 2*padded[tuple(mid)] + padded[tuple(high)]) / 4
            return field

        def fields(x, velocity):
            mass_fraction = np.histogramdd(x, bins=bins)[0] / len(x)
            # Uniform particle mass comes from the teacher, not an idealized volume.
            momentum = np.stack([np.histogramdd(x, bins=bins, weights=self.properties['particle_mass_kg'] * velocity[:, i])[0]
                                 for i in range(3)], axis=-1) / cell_volume
            return smooth(mass_fraction), smooth(momentum)

        predicted_mass, predicted_momentum = fields(np.asarray(positions), np.asarray(velocities))
        true_mass, true_momentum = fields(np.asarray(teacher_positions), np.asarray(teacher_velocities))
        return {'smoothed_mass_grid_l1': float(np.abs(predicted_mass-true_mass).sum() / true_mass.sum()),
                'momentum_grid_rmse_kg_m2_s': float(np.sqrt(np.mean(np.sum((predicted_momentum-true_momentum)**2, axis=-1))))}
