# Mesh inspection

Steps 2 and 3 load triangle OBJ geometry, convert explicit source units to metres,
rotate to a right-handed y-up frame, and center a solid at its uniform-density
center of mass after solid checks pass. Boundary samples are not generated yet.
Step 4 constructs and verifies an inward surface in that same physical body frame.
Step 5 now places libigl blue-noise boundary samples on the accepted inset and
checks spacing, finite-probe coverage, and inward placement before export.

From the AppleSplash_3d worktree:

```bash
uv sync --locked --extra mesh-sampling
uv run --locked --extra mesh-sampling python -m mesh_sampling fixtures
uv run --locked --extra mesh-sampling python -m mesh_sampling inspect assets/sources/fixtures/box/request.json
uv run --locked --extra mesh-sampling python -m mesh_sampling inspect assets/sources/fixtures/sphere/request.json --no-view
```

The interactive preview offers physical mesh edges, optional mesh vertices,
coordinate axes, center of mass, dimensions, and checks. Problem faces can be
colored by the self-intersection overlay; nonmanifold vertices are marked red.
The vertices are the
original mesh vertices, not the future boundary samples. Polyscope needs a working
OpenGL environment; --no-view initializes no graphics and prints a JSON report.

For a headless graphical preview on a compatible EGL system:

```bash
uv run --locked --extra mesh-sampling python -m mesh_sampling inspect assets/sources/fixtures/box/request.json --backend openGL3_egl --screenshot outputs/mesh_inspection/box.png
```

Screenshots must have a new filename. openGL_mock can exercise registration and
the UI without a real renderer, but its output is not a visual rendering check.

Copy a fixture request beside your own source OBJ and change source_mesh, the unit
scale, and rotation. Paths are relative to the request JSON. A source_unit_m of
0.001 converts millimetres to metres. Rotation tolerance is absolute 1e-10 for
orthogonality and determinant +1; reflections are rejected. Spacing and inset are
positive metre values stored for later sampling, not applied during inspection.
No universal mesh inset default is assumed.

Original files are never repaired or overwritten. The importer discards materials
and UV references only in memory, preserving position topology. It rejects
polygons instead of implicitly triangulating them. Readable geometry failing
solid checks remains viewable without COM centering, returns CLI status 1, and has
no trusted physical volume. Basic checks cover edge incidence, winding, connected
components, duplicate/degenerate faces, unused vertices, and signed volume.
Step 3 also checks vertex links and self-intersections, including coplanar overlap
and overlap between faces sharing an edge or vertex. Normal shared topology is
allowed. Nonadjacent faces touching geometrically are rejected even at one point.

A vertex link is the ring of opposite edges around a vertex. It must be one cycle
for an interior vertex, or one path for a boundary vertex; the separate closure
check rejects boundary edges for a supported solid. Multiple rings at one vertex
describe a pinched surface and fail validation even if every edge has two faces.

Libigl's find_self_intersections uses spatial bounding boxes and geometric
predicates. Its adjacent-face handling uses numerical tolerances, so this is not
a formal exact-arithmetic certificate. Intersection input is translated and scaled
to unit maximum extent; exported coordinates stay in metres. Near-degenerate
cases can depend on floating-point roundoff. Degeneracy and volume thresholds are
also relative to object extent; very thin features may be rejected. Degenerate or
duplicate triangles block validation and skip the intersection backend explicitly,
with a null intersection count instead of a misleading zero.

The JSON field solid_checks_passed governs CLI success and COM centering.
basic_solid_checks_passed retains the earlier topology/volume result, so you can
see when a mesh passes the simple checks but fails step 3. No repairs are applied.

Inspect the intentional failure examples (each command returns status 1):

```bash
uv run --locked --extra mesh-sampling python -m mesh_sampling inspect assets/sources/fixtures/open_box/request.json
uv run --locked --extra mesh-sampling python -m mesh_sampling inspect assets/sources/fixtures/crossed_sphere/request.json
uv run --locked --extra mesh-sampling python -m mesh_sampling inspect assets/sources/fixtures/pinched_sphere/request.json
```

Inspections are cached under assets/prepared/inspection/<preparation_id>/.
Use --asset-root to select another cache directory. Repeated requests load and
hash-check saved geometry without repeating mesh integration. Cache hits still
hash the source and generator files. See assets/README.md for ownership and layout.

Focused checks, with no graphics:

```bash
uv run --locked --extra mesh-sampling python -m unittest discover -s tests/mesh_sampling -p 'test_*.py' -v
```

Implementation is split into config.py (request validation), mesh_io.py (geometry
and transforms), validation.py (basic solid checks), asset_io.py (cache), preview.py
(Polyscope), fixtures.py (source fixtures), and __main__.py (CLI). Trimesh supplies
OBJ parsing and volume integration; Polyscope supplies the preview. Libigl supplies
intersection detection and brings SciPy as a dependency. The verified environment
locks libigl 2.6.3. No rtree, splashsurf, or Blender dependency is needed.

Backend reference: [libigl predicates documentation](https://libigl.github.io/libigl-python-bindings/api/igl_predicates/).
The library handles difficult triangle predicates while our code defines accepted
topology, failure messages, stable face IDs, and the asset contract.

## Physical mass properties

Inspection now computes uniform-solid mass properties from the validated physical
mesh in metres. The full inertia tensor is about the physical center of mass,
aligned with the existing body-local y-up axes. No principal-axis rotation is
applied, and off-diagonal entries are retained. Trimesh performs polyhedral volume
integration; neither the inset nor boundary particles contribute physical mass.

All three cache stages store the same block at
`metadata.json -> inspection -> mass_properties`. The inspect CLI also prints it.
It includes `volume_m3`, `center_of_mass_m` (near zero in the COM frame),
`reference_density_kg_m3` (1 kg/m³), `mass_reference_kg`, and the full 3 by 3
`inertia_reference_kg_m2`, plus the model, method, source geometry and frame.
The tensor's units are kg·m² at the stated reference density.

For a positive experiment density rho in kg/m³, use:

```python
properties = metadata['inspection']['mass_properties']
mass_kg = rho * properties['volume_m3']
inertia_body_kg_m2 = np.asarray(properties['inertia_reference_kg_m2']) * (
    rho / properties['reference_density_kg_m3']
)
```

The physical properties are independent of spacing, inset and sample seed.
Invalid solids receive `mass_properties: null`. Nonfinite, asymmetric, nonpositive
or otherwise invalid inertia makes inspection diagnostic-only, with no trusted
physical volume or COM frame. Validation checks principal-moment triangle
inequalities as well as positive eigenvalues. A computed COM more than 1e-10
times object extent from the body origin fails; tensor tolerances scale with the
tensor magnitude. Geometry and inertia units must remain consistent.

Changing preparation code creates a new cache identity. Old caches are retained;
rerun the usual sample command to generate assets with these properties. Runtime
density scaling and collision geometry belong to the simulator: the pipeline keeps
these physical properties independent of the contact proxy. Versioned example
bundles under `assets/runtime/` remain fixed when local preparation creates new IDs.

Backend reference: [trimesh mass properties](https://trimesh.org/trimesh.triangles.html#trimesh.triangles.mass_properties).

## Inward surface construction

Use the new inset_request.json supplied beside each fixture. This adds explicit
accuracy settings to the original preparation request:

```json
"offset": {
  "grid_resolution": 64,
  "error_tolerance_m": 0.001,
  "probe_count": 4096
}
```

Grid resolution is libigl's longest-axis grid setting, including its padding
conventions. Actual grid shape and physical spacing are recorded in the result.
The initial tool accepts integers 8 through 160 to bound dense-grid work. Allowed
error must be positive and smaller than inward_offset_m; probe_count defaults to
4096 and must be between 64 and 100000. Probe count describes diagnostic points,
not the number of future boundary samples. The example tolerance is a coarse
geometry trial, not a calibrated fluid-boundary setting.

```bash
uv run --locked --extra mesh-sampling python -m mesh_sampling inset assets/sources/fixtures/box/inset_request.json
uv run --locked --extra mesh-sampling python -m mesh_sampling inset assets/sources/fixtures/sphere/inset_request.json --no-view
uv run --locked --extra mesh-sampling python -m mesh_sampling inset assets/sources/fixtures/concave_prism/inset_request.json
```

Libigl extracts signed distance = -inward_offset_m using marching cubes. Its
pseudonormal distance queries assume the validated closed physical solid. The
temporary grid returned by offset_surface is not exported as a general SDF:
libigl only computes correct distances near the selected level.

Generated marching-cubes geometry may contain duplicated points and zero-area
triangles at grid-aligned planes. The tool merges duplicates at 1e-10 times the
generated extent, removes triangles below the recorded double-area threshold,
and compacts unused indices. Metadata records counts and maximum merge movement.
This explicit cleanup applies only to generated geometry. It does not repair,
reorient, recenter, or change the physical mesh. Solid checks run after cleanup.

Acceptance requires a closed, connected, consistently oriented inset without
detected self-intersections, positive volume smaller than the physical volume,
and, by default, unchanged Euler characteristic (V-E+F). An explicit
`offset.allow_topology_change: true` accepts a changed Euler characteristic and
records it in the topology metadata and warnings shown in Polyscope. This permits
reviewed thin-feature loss, such as the apple stem at the current resolution.
The default is false; the value must be a JSON boolean. Disconnected erosion,
invalid solids, outside points and excessive offset errors still fail. These
topology checks cannot prove that every thin feature survived.
A requested inset at or beyond half the shortest physical bounding-box dimension
is rejected early; smaller insets can still fail for a thin local feature.

Accuracy queries include all inset vertices, every triangle centroid, and seeded
area-weighted surface probes. Signed distance is recomputed against the original
physical mesh, independently of the extraction grid. All query points must be
strictly inside and their maximum measured absolute offset error must meet the
requested tolerance. The report includes minimum, mean, 95th-percentile, and
maximum errors for each population. Finite probes estimate error, not a global
mathematical bound. An accurate inset of a triangulated sphere still inherits
that physical mesh's difference from an analytic sphere.

Inset assets live in assets/prepared/inset/<preparation_id>/ and contain both
physical_mesh.obj and inset_mesh.obj, geometry.npz, vertex/face-centroid errors, and metadata.
The physical source-to-body transform is preserved; the inset is never centered
on its own COM. The preview shows the physical wireframe and inset with optional
face-centroid or vertex-error coloring; the opaque physical surface can be enabled separately.

Failed extraction/quality results are saved with status failed and
inset_checks_passed false, and return CLI exit code 1. Empty failures have no inset
triangles. Failed diagnostic caches never become accepted assets upon reuse.
Invalid physical inputs are rejected before extraction. Repeating an unchanged
request verifies and loads the cached geometry; changed accuracy settings create
a separate preparation. A coarse failure suggests reviewing the diagnostics and
trying a finer grid, not silently relaxing the tolerance.

For a headless screenshot on an EGL-capable machine:

```bash
uv run --locked --extra mesh-sampling python -m mesh_sampling inset assets/sources/fixtures/box/inset_request.json --backend openGL3_egl --screenshot outputs/my_inset_preview/box.png
```

No boundary samples or Bell-style relaxation are generated in step 4. The grid
and offset construction follow the distance-field idea in Bell et al. 2005, but
libigl uses marching cubes rather than their marching tetrahedra. Point placement
and any relaxation belong to step 5. No additional dependency is needed for step 4.

## Boundary surface sampling

The first sampler uses libigl.blue_noise on the accepted inset. There is no
relaxation stage and no PyMeshLab dependency. The target_spacing_m value is passed
as the minimum Euclidean separation, not as a fluid particle radius or SPH support.
The resulting sample count follows surface area and spacing; it is not prescribed.

Use a fixture's sampling_request.json. It retains the explicit inset settings and adds:

```json
"sampling": {
  "coverage_tolerance_m": 0.00625,
  "probe_count": 4096
}
```

Coverage tolerance is an explicit positive metre distance. Probe count defaults
to 4096 and accepts integers from 64 through 100000. The example tolerance is
1.25 times the 5 mm sample spacing, a geometric trial rather than physical calibration.

```bash
uv run --locked --extra mesh-sampling python -m mesh_sampling sample assets/sources/fixtures/box/sampling_request.json
uv run --locked --extra mesh-sampling python -m mesh_sampling sample assets/sources/fixtures/sphere/sampling_request.json --no-view
uv run --locked --extra mesh-sampling python -m mesh_sampling sample assets/sources/fixtures/concave_prism/sampling_request.json
```

The worker uses the library implementation for sampling. The verified Linux
libigl 2.6.3 Python binding has no seed argument: its default mt19937 generator
is seeded from std::rand(). A fresh subprocess sets libc srand from the request's
32-bit seed and calls libigl once. This avoids changing the parent's global random
state. The adapter explicitly rejects unverified OS/library versions. Libigl is
pinned to 2.6.3, and the asset identity records platform, architecture, libc,
Python, geometry-library versions, settings, and code/source hashes. Regeneration
is reproducible within that recorded environment, not promised across platforms.

Diagnostic random-surface queries use libigl's separate signed-int seed interface:
inset probes use seed & 0x7fffffff; coverage probes use
(seed XOR 0x9e3779b9) & 0x7fffffff. Effective probe seeds are recorded. The actual
blue-noise generator receives the complete 32-bit request seed. Native candidate
allocation is bounded to an estimated 2 million points, and the child has a
180-second limit; choose coarser spacing if the allocation estimate is rejected.

Samples are sorted lexicographically by x,y,z for stable IDs. Independent checks
measure nearest-neighbor separation, mesh membership, physical inward offset,
and nearest-sample distances at every inset vertex, triangle centroid, and
independent area-weighted probe. Missing patches can fail coverage even when
separation passes. Coverage distances are Euclidean: they do not certify separate
coverage of opposing sheets across a very narrow gap. Finite probes also cannot
prove absence of all small holes. Physical containment still requires simulation checks.

Outputs live in assets/prepared/samples/<preparation_id>/ and include:

- samples.csv: sample_id,x_m,y_m,z_m, in the physical body's COM frame.
- samples.npz: points, source face IDs, barycentric coordinates, spacing and coverage diagnostics.
- physical_mesh.obj and inset_mesh.obj: geometry in the same frame.
- metadata.json: preparation identity, transforms, inherited geometry checks, and sampling acceptance.

Every sample must lie strictly inside the physical solid and on the inset within
roundoff; its physical offset error must meet the inset's tolerance. Minimum
separation and maximum measured coverage distance must pass their stated settings.
Rejected quality results are saved with status failed and sampling_checks_passed
false, return exit code 1, and remain failed on reuse. Repeated accepted requests
hash-check and load the saved samples. Reference physical mass and inertia are
inherited under inspection.mass_properties. No Akinci weights, per-point physical
experiment-specific masses or collision proxies are exported. The simulator supplies
material scaling and its Bullet adapter; `dynamic_body_ready: false` describes the
standalone export, not whether the simulator can use it for a dynamic body.

Polyscope displays boundary samples with the physical wireframe. Toggle the inset
surface to inspect alignment. The optional coverage-probe cloud colors empty
regions by nearest-sample distance; sample coloring can show neighbor separation.
Both visual structures use diagnostic data retained in the asset.

The CLI still requires the source and request for cache verification. Exported
geometry and sample arrays are self-contained inputs for a future runtime loader.
No fluid solver code is changed by these Python tools.
