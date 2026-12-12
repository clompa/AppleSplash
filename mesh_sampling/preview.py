"""Polyscope inspection of physical geometry; no reconstruction or physics."""
from pathlib import Path
import numpy as np


def show(vertices, faces, report, *, inset=None, samples=None, screenshot=None, backend='auto'):
    """Display edges, optional source vertices, axes and a trusted COM if available.

    Import graphics lazily so headless inspection and tests need no GL context.
    A screenshot is a one-frame preview rather than an interactive window.
    """
    import polyscope as ps
    import polyscope.imgui as ui

    # Validate screenshot destinations before initializing graphics.
    target = None if screenshot is None else Path(screenshot).resolve()
    if target is not None and target.exists():
        raise ValueError(f'Screenshot already exists: {target}')
    ps.set_use_prefs_file(False)
    ps.init(backend=backend)
    ps.set_up_dir('y_up')
    ps.set_ground_plane_mode('none')
    mesh = ps.register_surface_mesh('physical mesh [m]', vertices, faces, smooth_shade=False)
    mesh.set_edge_width(1.0)
    ps.register_point_cloud('mesh vertices (not boundary samples)', vertices, enabled=False)

    # Keep physical geometry as an optional wireframe in inset mode. Both surfaces
    # share the physical COM frame; toggles expose their relative placement.
    if inset is not None and len(inset.faces):
        mesh.set_enabled(False)
        edges = np.unique(np.sort(np.vstack((faces[:, [0, 1]], faces[:, [1, 2]],
                                             faces[:, [2, 0]])), axis=1), axis=0)
        ps.register_curve_network('physical surface edges', vertices, edges,
                                  color=(.35, .35, .35), radius=.0005)
        inner = ps.register_surface_mesh('inset surface [m]', inset.vertices, inset.faces,
                                         color=(.9, .55, .15), smooth_shade=False)
        inner.set_edge_width(.3)
        if 'accuracy' in inset.report:
            inner.add_scalar_quantity('offset error at vertices [m]', inset.vertex_errors,
                                      enabled=False)
            inner.add_scalar_quantity('offset error at triangle centroids [m]', inset.face_errors,
                                      defined_on='faces', enabled=samples is None)
        if samples is not None:
            inner.set_enabled(False)

    # Surface samples are distinct from the mesh's original vertices. Independent
    # probe coloring is optional so gaps can be inspected without obscuring points.
    if samples is not None:
        data = samples.arrays
        cloud = ps.register_point_cloud('boundary samples', data['positions'], color=(1., .45, .05))
        cloud.set_radius(samples.report['target_spacing_m'] * .12, relative=False)
        cloud.add_scalar_quantity('nearest sample distance [m]', data['nearest_distances'])
        probes = ps.register_point_cloud('independent coverage probes', data['coverage_probes'],
                                         enabled=False)
        probes.add_scalar_quantity('distance to nearest sample [m]', data['coverage_distances'], enabled=True)

    # Face IDs refer to the exported triangle order, making problems traceable.
    checks = report['checks']
    pairs = checks['self_intersecting_face_pairs']
    if pairs:
        mask = np.zeros(len(faces))
        mask[np.unique(pairs)] = 1
        mesh.add_scalar_quantity('self-intersection faces', mask, defined_on='faces', enabled=True)
    if checks['nonmanifold_vertex_ids']:
        ps.register_point_cloud('nonmanifold vertices',
                                 vertices[checks['nonmanifold_vertex_ids']], color=(1., .1, .1))

    # Put the coordinate triad at the origin. For failed solids this is the source
    # origin after scaling/rotation, not an asserted center of mass.
    length = max(float(np.ptp(vertices, axis=0).max()) * .25, 1e-6)
    for axis, name, color in zip(np.eye(3), ('x', 'y up', 'z'),
                                 ((1., .2, .2), (.2, .8, .2), (.2, .3, 1.))):
        ps.register_curve_network(name, np.array([np.zeros(3), axis * length]),
                                  np.array([[0, 1]]), color=color)
    if report['frame'] == 'body_com':
        ps.register_point_cloud('center of mass', np.zeros((1, 3)), color=(1., .6, .1))

    def panel():
        ui.TextUnformatted('Mesh preparation' if samples is not None else
                           'Mesh inspection; boundary samples have not been generated')
        ui.TextUnformatted(f"Frame: {report['frame']} | metres | y up")
        ui.TextUnformatted(f"Vertices: {len(vertices)} | triangles: {len(faces)}")
        ui.TextUnformatted('Dimensions [m]: ' + ', '.join(f'{x:.6g}' for x in report['dimensions_m']))
        volume = report['physical_volume_m3']
        ui.TextUnformatted('Physical volume [m^3]: ' +
                           ('unavailable' if volume is None else f'{volume:.6g}'))
        ui.TextUnformatted(f"Solid checks passed: {report['solid_checks_passed']}")
        for issue in report['issues']:
            ui.TextUnformatted(issue)
        ui.TextUnformatted(f"Self-intersections checked: {checks['self_intersections_checked']}")
        ui.TextUnformatted(f"Nonmanifold vertices: {checks['nonmanifold_vertices']}")
        if inset is not None:
            ui.Separator()
            ui.TextUnformatted(f"Inset accepted: {inset.report['inset_checks_passed']}")
            ui.TextUnformatted(f"Requested inset [m]: {inset.report['inward_offset_m']:.6g}")
            if 'accuracy' in inset.report:
                error = inset.report['accuracy']['all_queries']['absolute_error_max_m']
                ui.TextUnformatted(f'Max measured error [m]: {error:.6g}')
            for issue in inset.report['issues']:
                ui.TextUnformatted(issue)
            for warning in inset.report.get('warnings', []):
                ui.TextUnformatted('Warning: ' + warning)
        if samples is not None:
            ui.Separator()
            quality = samples.report['measurements']
            ui.TextUnformatted(f"Samples: {samples.report['sample_count']} | accepted: {samples.report['sampling_checks_passed']}")
            ui.TextUnformatted(f"Minimum separation [m]: {quality['nearest_neighbor']['min_m']:.6g}")
            ui.TextUnformatted(f"Max measured coverage distance [m]: {quality['coverage']['max_m']:.6g}")
            for issue in samples.report['issues']:
                ui.TextUnformatted(issue)

    # Reuse the renderer's y-up convention but fit this object's geometry directly.
    ps.set_user_callback(panel)
    center = (vertices.min(axis=0) + vertices.max(axis=0)) / 2
    scale = max(float(np.ptp(vertices, axis=0).max()), 1e-6)
    ps.look_at(center + scale * np.array([1.3, .9, 1.5]), center)
    if target is None:
        ps.show()
    else:
        target.parent.mkdir(parents=True, exist_ok=True)
        ps.frame_tick()
        ps.screenshot(str(target), transparent_bg=False, include_UI=True)
