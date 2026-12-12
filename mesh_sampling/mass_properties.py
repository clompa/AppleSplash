"""Uniform-solid mass properties from the physical mesh, independent of sampling."""
import numpy as np
import trimesh

REFERENCE_DENSITY_KG_M3 = 1.0


def compute_mass_properties(vertices, faces):
    """Integrate a validated physical solid in metres, already in its COM frame.

    The caller must first run full solid validation, including intersections.
    Local closure/winding checks here are not a replacement for that validation.
    Trimesh integrates the enclosed volume, not a thin shell or point masses.
    The tensor is about the integrated COM, aligned with the supplied body axes.
    """
    solid = trimesh.Trimesh(vertices=vertices, faces=faces, process=False)
    if not solid.is_watertight or not solid.is_winding_consistent:
        raise ValueError('Mass properties require a closed, consistently oriented solid')
    solid.density = REFERENCE_DENSITY_KG_M3
    properties = solid.mass_properties
    volume = float(properties.volume)
    mass = float(properties.mass)
    center = np.asarray(properties.center_mass, dtype=float)
    inertia = np.asarray(properties.inertia, dtype=float)
    if (center.shape != (3,) or inertia.shape != (3, 3) or
            not np.isfinite(volume) or not np.isfinite(mass) or
            not np.isfinite(center).all() or not np.isfinite(inertia).all()):
        raise ValueError('Mass properties must contain finite volume, mass, COM and 3 by 3 inertia')
    extent = float(np.ptp(vertices, axis=0).max())
    if volume <= extent**3 * 1e-12 or mass <= 0:
        raise ValueError('Mass properties require positive, non-negligible enclosed volume and mass')
    if not np.isclose(mass, REFERENCE_DENSITY_KG_M3 * volume, rtol=1e-12, atol=0):
        raise ValueError('Reference mass must equal reference density times physical volume')
    if np.linalg.norm(center) > extent * 1e-10:
        raise ValueError('Physical mesh must be centered at its COM before exporting mass properties')

    # Tolerances scale with the tensor, avoiding an absolute tolerance that could
    # hide a bad tensor for a small object. Never discard off-diagonal entries.
    tolerance = float(np.abs(inertia).max()) * 1e-10
    if not np.allclose(inertia, inertia.T, rtol=0, atol=tolerance):
        raise ValueError('Physical inertia tensor must be symmetric')
    moments = np.linalg.eigvalsh((inertia + inertia.T) * .5)
    if not np.isfinite(moments).all() or moments[0] <= 0:
        raise ValueError('Physical inertia tensor must have positive eigenvalues')
    if moments[2] > moments[0] + moments[1] + tolerance:
        raise ValueError('Physical inertia principal moments must satisfy the triangle inequality')

    return {'model': 'uniform_density_solid', 'source_geometry': 'physical_mesh',
            'method': 'trimesh.mass_properties / polyhedral volume integrals',
            'frame': 'body_com', 'inertia_about': 'physical_center_of_mass',
            'reference_density_kg_m3': REFERENCE_DENSITY_KG_M3,
            'volume_m3': volume, 'mass_reference_kg': mass,
            'center_of_mass_m': center.tolist(),
            'inertia_reference_kg_m2': inertia.tolist()}
