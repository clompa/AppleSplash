"""Solid checks without repairs: topology first, then triangle intersections."""
import numpy as np


def basic_checks(vertices, faces):
    """Return measured topology and blocking issues; self-intersections are unchecked.

    Shared edge incidence checks closure and winding. A small union-find groups
    triangles connected by edges, so touching at a single vertex is not a join.
    """
    triangles = vertices[faces]
    extent = float(np.ptp(vertices, axis=0).max())
    double_area = np.linalg.norm(np.cross(triangles[:, 1] - triangles[:, 0],
                                         triangles[:, 2] - triangles[:, 0]), axis=1)
    degenerate = int((double_area <= 64 * np.finfo(float).eps * extent**2).sum())
    directed = np.concatenate((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
    edges, inverse, counts = np.unique(np.sort(directed, axis=1), axis=0,
                                      return_inverse=True, return_counts=True)
    direction = np.where(directed[:, 0] < directed[:, 1], 1, -1)
    balance = np.bincount(inverse, weights=direction, minlength=len(edges))
    winding = int(((counts == 2) & (balance != 0)).sum())

    # Union triangles sharing an edge; NumPy supplies the grouping deterministically.
    parent = list(range(len(faces)))
    def root(index):
        while parent[index] != index:
            parent[index] = parent[parent[index]]
            index = parent[index]
        return index

    first = {}
    owners = np.tile(np.arange(len(faces)), 3)
    for edge, owner in zip(inverse, owners):
        previous = first.setdefault(int(edge), int(owner))
        parent[root(int(owner))] = root(previous)
    components = len({root(i) for i in range(len(faces))})
    duplicates = len(faces) - len(np.unique(np.sort(faces, axis=1), axis=0))
    unused = len(vertices) - len(np.unique(faces))
    measurements = {'boundary_edges': int((counts == 1).sum()),
                    'nonmanifold_edges': int((counts > 2).sum()),
                    'inconsistent_winding_edges': winding, 'degenerate_triangles': degenerate,
                    'duplicate_triangles': duplicates, 'unused_vertices': unused,
                    'edge_connected_components': components,
                    'self_intersections_checked': False,
                    'vertex_manifoldness_checked': False}
    issues = [f'{key}: {measurements[key]}' for key in
              ('boundary_edges', 'nonmanifold_edges', 'inconsistent_winding_edges',
               'degenerate_triangles', 'duplicate_triangles', 'unused_vertices')
              if measurements[key]]
    if components != 1:
        issues.append(f'Expected one edge-connected surface, found {components}')
    return measurements, issues


def nonmanifold_vertices(vertex_count, faces):
    """Find vertices whose incident triangles do not form one disk or boundary fan.

    Remove a vertex from each incident triangle: the remaining edges form its
    'link'. A manifold interior vertex has one cyclic link; a boundary vertex
    has one path. Multiple cycles at a pinched vertex fail even if every mesh
    edge has exactly two incident triangles. Unused vertices are checked elsewhere.
    """
    links = [[] for _ in range(vertex_count)]
    for a, b, c in faces:
        links[a].append((int(b), int(c)))
        links[b].append((int(c), int(a)))
        links[c].append((int(a), int(b)))
    bad = []
    for vertex, edges in enumerate(links):
        if not edges:
            continue
        adjacency = {}
        for a, b in edges:
            adjacency.setdefault(a, []).append(b)
            adjacency.setdefault(b, []).append(a)

        # Traverse the link, checking connectivity as well as node degree.
        pending = [next(iter(adjacency))]
        visited = set()
        while pending:
            node = pending.pop()
            if node not in visited:
                visited.add(node)
                pending.extend(neighbor for neighbor in adjacency[node] if neighbor not in visited)
        degrees = [len(neighbors) for neighbors in adjacency.values()]
        simple = len({tuple(sorted(edge)) for edge in edges}) == len(edges)
        cycle_or_path = all(d in (1, 2) for d in degrees) and degrees.count(1) in (0, 2)
        if (not simple or any(a == b for a, b in edges) or not cycle_or_path or
                len(visited) != len(adjacency)):
            bad.append(vertex)
    return bad


def solid_checks(vertices, faces):
    """Extend topology checks with vertex links and libigl intersection detection.

    Libigl distinguishes normal shared edges/vertices from overlapping triangles,
    and uses an AABB tree to avoid testing every pair. Adjacent-face tests have
    floating-point tolerances; this is a geometric diagnostic, not formal proof.
    Degenerate/duplicate faces already fail and are not passed to the backend.
    """
    from igl.predicates import find_self_intersections

    checks, issues = basic_checks(vertices, faces)
    checks['basic_topology_checks_passed'] = not issues
    bad_vertices = nonmanifold_vertices(len(vertices), faces)
    checks.update(vertex_manifoldness_checked=True,
                  nonmanifold_vertices=len(bad_vertices),
                  nonmanifold_vertex_ids=bad_vertices,
                  self_intersection_backend='libigl.predicates.find_self_intersections',
                  self_intersecting_face_pairs=[], self_intersection_pair_count=None)
    if bad_vertices:
        issues.append(f'nonmanifold_vertices: {len(bad_vertices)}; triangles do not form one fan')

    # Keep a measurable numerical scale for the backend's adjacent-face tolerances.
    # Only this temporary array is normalized; exported geometry remains in metres.
    if checks['degenerate_triangles'] or checks['duplicate_triangles']:
        checks['self_intersection_skip_reason'] = 'Repair degenerate/duplicate faces explicitly first'
        return checks, issues
    extent = float(np.ptp(vertices, axis=0).max())
    normalized = (vertices - vertices.min(axis=0)) / extent
    _, pairs, _ = find_self_intersections(normalized, np.asarray(faces, dtype=np.int64))
    pairs = sorted({tuple(sorted(map(int, pair))) for pair in pairs})
    checks.update(self_intersections_checked=True,
                  self_intersection_pair_count=len(pairs),
                  self_intersecting_face_pairs=[list(pair) for pair in pairs],
                  intersection_coordinate_scale_m=extent)
    if pairs:
        issues.append(f'self_intersection_pairs: {len(pairs)}; faces overlap beyond shared topology')
    return checks, issues
