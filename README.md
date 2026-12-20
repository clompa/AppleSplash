# Splash & Float: first 2D DFSPH implementation

A readable C++17 dam-break simulator using Eigen, with optional OpenMP particle loops. The numerical
solver, experiment recorder, and optional Polyscope viewer are separate. This is
an educational baseline, not an experimentally validated water solver.

Walls use Akinci surface samples with effective boundary volumes (areas in 2D),
shared by both DFSPH projections. Configurable circles and rectangles support
static, prescribed and dynamic motion. Bullet 3.24 handles planar solid motion
and tank contact; opposite DFSPH pressure impulses provide two-way coupling. Independent operator checks and
recorded hydrostatic/impact/dam-break experiments exercise this implementation.
Known limitations include numerical dissipation, free-surface deficiency and a
local compression peak above the regression threshold; measured results appear below.

## Named experiments

Ready-to-run examples live in `experiments/reference_cases/`:
`dam_break.json` (3,000 particles, 3 s, 2 m side walls), `hydrostatic.json`
and `hydrostatic_half_dt.json` (5 s each). All explicitly enable divergence
correction and use the 1.3 boundary offset. `dam_break` selects the default example.

Original numbered runs and other configs live in `experiments/clompa_experiments/`;
their values are unchanged. Its `legacy/long_dam_break.json` contains retired
solver settings and must be migrated before rerunning; it is excluded from the
named experiment list. The launcher discovers both folders and prefers reference
cases for shared names; `--config` selects any specific file. The disabled
hydrostatic config matches `hydrostatic_half_dt.json`. Run one experiment
at a time. Existing output IDs are never overwritten.

```bash
python3 scripts/experiment.py list
python3 scripts/experiment.py run 01_hydrostatic
# Or detach one supervisor; this does not queue the other experiments:
python3 scripts/experiment.py start 02_hydrostatic_half_dt
python3 scripts/experiment.py status 02_hydrostatic_half_dt
# Once finished (install analysis dependencies with uv sync --locked):
.venv/bin/python scripts/analyze_experiment.py 02_hydrostatic_half_dt --compare-to 01_hydrostatic
```

All files belong to `outputs/<experiment_id>/`: `input.json`, a frozen `simulator`,
`console.log`, `status.json`, source/build provenance, and `records/` containing the
simulator CSVs, frames and summary. `analysis/` holds derived reports and plots.
Source and binary snapshots are captured **before** this managed run starts.
The lower-level launchers below retain their original flat record-directory layout.
Pass the `records/` directory when using those replay, plotting or video tools:

```bash
./scripts/view_experiment.sh outputs/01_hydrostatic/records
uv run --locked python scripts/video.py outputs/01_hydrostatic/records
```

The November comparison campaign lives in `experiments/29nov_milestone/`, with
matched copies under `divergence_off/`. Build once, then launch a bounded batch:

```bash
MILESTONE_JOBS=2 MILESTONE_PREFIX=29nov_repeat bash experiments/29nov_milestone/run_all.sh
MILESTONE_JOBS=2 MILESTONE_PREFIX=29nov_off_repeat bash experiments/29nov_milestone/divergence_off/run_all.sh
```

Both runners use the managed launcher, so each `outputs/<prefix>_<case>/` owns
its frozen inputs/executable, source provenance, `status.json`, console log and
`records/`. Derived plots go in `analysis/`. Choose a new prefix for repeat runs;
existing outputs are never overwritten. The personal presentation workspace at
`artifacts/29nov_progress_presentation/` is preserved locally and ignored.

Recorded outputs, executables and personal reference documents are ignored by Git.
A fresh clone reproduces results from the committed configs and analysis scripts;
it does not include local recordings or the preserved legacy executable.

## Three-second 3D water-only dam break

The initial qualitative test is `experiments/3d/dam_break_3d.json`: 2,250 particles,
2 cm spacing, three simulated seconds, and an open tank with five Akinci faces.
It uses full kernel support 4 cm, boundary spacing 2 cm, inward offset 0.6 fluid
spacings, Jacobi relaxation 0.5, and both pressure stages. XSPH stays disabled.
These are a starting demonstration, not a calibrated reference experiment.

From `/home/clompa/spaces/AppleSplash/AppleSplash_3d`:

```bash
./scripts/build.sh
python3 scripts/experiment.py run dam_break_3d --no-build
./scripts/view_experiment.sh outputs/dam_break_3d/records
./scripts/view_live.sh experiments/3d/dam_break_3d.json
.venv/bin/python scripts/plot.py outputs/dam_break_3d/records \
  --out outputs/dam_break_3d/analysis
```

Each output ID must be new. For another run, use a new name and
`--config experiments/3d/dam_break_3d.json`. The managed worker preserves input,
executable, source/provenance, logs, status and records in that experiment folder.
Check `records/metadata.json`: `parallel.backend` should be `OpenMP` and the
thread limit should match your environment (four by default).

The Polyscope viewer selects the dimension from the configuration or recorded
config. In 3D, use orbit navigation to inspect native XYZ particles, velocity and
scalar fields; tank boundary samples can be enabled separately. Live mode is not
recorded. Replay advances saved frames per display refresh, not necessarily in
real time. Snapshots use a simple Matplotlib 3D scatterplot with y up, a fixed tank
view and a count of particles outside the full XYZ tank. No surface reconstruction
or Blender stage is needed. The separate legacy `scripts/video.py` remains a 2D
tool; this change does not extend its video export or the rendering pipeline.

## Fixed prepared 3D mesh

`experiments/3d/fixed_sphere_3d.json` and `experiments/3d/fixed_apple_3d.json` are
matching three-second examples using the prepared sphere and concave apple.
They share the tank, fluid resolution, body pose, material density and solver
settings. They test loading and static fluid interaction; their asset
spacing/inset and startup density are not calibrated physical references.

```bash
python3 scripts/experiment.py run fixed_sphere_3d --no-build
./scripts/view_experiment.sh outputs/fixed_sphere_3d/records
./scripts/view_live.sh experiments/3d/fixed_sphere_3d.json
# Same scene with the prepared apple:
python3 scripts/experiment.py run fixed_apple_3d --no-build
./scripts/view_experiment.sh outputs/fixed_apple_3d/records
./scripts/view_live.sh experiments/3d/fixed_apple_3d.json
```

Add one `scene.objects` entry to a 3D experiment:

```json
{
  "id": "sphere",
  "shape": "mesh",
  "asset": "../../assets/runtime/sphere/metadata.json",
  "motion": "static",
  "position": [0.12, 0.13, 0.12],
  "orientation": [1, 0, 0, 0],
  "density": 900
}
```

The example assets are frozen under `assets/runtime/sphere/` and
`assets/runtime/apple/`, so a fresh checkout can run them without generating a
local preparation cache. Each bundle contains the original exported metadata,
physical/inset meshes, sample CSV and NPZ, preserving their hashes and preparation
identity. New preparation runs still write to ignored `assets/prepared/`.

`asset` points to accepted **prepared metadata**, relative to the experiment file
(absolute paths also work). Position is the physical COM in metres; orientation
is a unit quaternion `[w,x,y,z]`. Density in kg/m³ scales the prepared reference
mass and full body-local COM inertia. The physical mesh defines initial water
exclusion with half a fluid spacing of clearance. It must be a valid closed solid,
fit inside the tank's side bounds, and remain above the floor; the top is open.
One prepared object is currently supported, with static, prescribed or dynamic
motion. Its initial physical mesh must fit the side bounds and stay above the floor.

Containment uses the [generalized winding number](https://igl.ethz.ch/projects/winding-number/):
the sum of oriented triangle solid angles distinguishes solid interior from
exterior, including concave notches. Nearest physical-triangle distance supplies
the signed-distance magnitude. Bounding-box rejection skips distant queries when
only containment or a clearance comparison is needed. The physical COM need not
lie inside a concave solid. Closure and consistent edge orientation are checked
at load time; the preparation pipeline still supplies the full solid validation.
These queries only control initialization and penetration measurements. Akinci
samples and pressure operators do not require convexity. Rigid collision proxies
are a separate representation, independent of these physical surfaces.

The loader verifies preparation status, units, COM frame, physical properties and
file hashes. Imported samples retain their own spacing and inset, with no second
offset or resampling. Akinci `V_b` is recomputed with the simulation kernel over
the combined tank/object samples and is independent of material density. Existing
density and both pressure projections consume these samples without a new solver.
Fluid-object handling uses Akinci pressure; no geometric runtime fallback is added.

In Polyscope's Structures panel, toggle `<id> physical mesh`, `<id> inset mesh`,
and `<id> boundary samples` independently. The physical mesh starts visible;
inset and sample points start hidden. Visibility choices survive frame changes.
Tank samples have their own separate toggle. Recordings copy the used prepared
files under `records/assets/` and use relative paths, so moving the complete
`records/` folder preserves replay without the original preparation cache.

## Dynamic prepared 3D objects

`experiments/3d/dynamic_apple_3d.json` and `dynamic_sphere_3d.json` are three-second
development demos with divergence tolerance 0.001. Their tuning is intentional:
the dynamic apple uses density tolerance 0.0001 and maximum timestep 0.004 s;
the fixed apple and sphere demos use 0.00001 and 0.001 s. These are evolving
examples, not matched or finalized baseline comparisons. The object responds to
gravity and the opposite pressure impulses from both DFSPH stages. Run the apple with:

```bash
python3 scripts/experiment.py run dynamic_apple_3d --no-build
./scripts/view_experiment.sh outputs/dynamic_apple_3d/records
./scripts/view_live.sh experiments/3d/dynamic_apple_3d.json
```

The object accepts `motion: "static"`, `"kinematic"`, or `"dynamic"`, plus optional
`linear_velocity: [vx,vy,vz]` in m/s and `angular_velocity: [wx,wy,wz]` in rad/s.
Both velocity vectors use WORLD axes. Static velocities must be zero. Kinematic
rates remain prescribed: `x(t)=x(0)+t*v`, with a world-axis rotation multiplied
on the left of the initial quaternion. Dynamic rates are initial conditions.

Bullet 3.24 owns spatial solid motion and the five finite tank walls. A convex
hull of each physical mesh's vertices, plus a small configured collision margin,
approximates solid contact. It fills concavities for solid contact only; the
physical mesh, inset, Akinci samples and penetration queries retain the original
concave geometry. Density scales ORIGINAL physical-mesh mass/inertia, not hull
properties. Metadata records this distinction. Collision decomposition is a
possible later refinement; it does not require replacing fluid geometry.

The full physical COM inertia is diagonalized once for Bullet. If Q maps principal
axes to asset axes, the engine uses `R_engine=R_body*Q`, hull vertices `Q^T*x_body`,
and the principal moments. Snapshots convert back using `R_body=R_engine*Q^T`.
This keeps off-diagonal inertia effects and preserves asset poses in configs,
recordings and visualization. Spatial gyroscopic motion uses Bullet's implicit
body-frame formulation. See the pinned [Bullet rigid-body implementation](https://github.com/bulletphysics/bullet3/blob/3.24/src/BulletDynamics/Dynamics/btRigidBody.cpp).

Coupling follows the existing sequential 2D schedule: predict boundary velocity,
solve density, advect fluid, solve divergence, then apply the accumulated reactions
and advance solids. Geometry is frozen inside each pressure solve. Bullet applies
physical gravity once; the fluid-side gravity prediction is not another solid
integration. Final sample positions/velocities and combined Akinci weights are
refreshed after solid motion. No fluid-object geometric fallback or damping is added.
Normal-contact impulse work uses substep-start inertia and excludes gyroscopic
integration and Bullet's split positional stabilization.

## Local experiment batches

`scripts/local_batch.sh` runs an editable list of config paths sequentially,
building once. Its default queue selects the apple drop, apple dam break and
water-only dam break from `experiments/3d/object_baseline/`. The renamed coarse water-only suite lives in
`experiments/3d/baseline_short/`, with numbered `01_short_...` config names.

```bash
./scripts/local_batch.sh --plot
./scripts/local_batch.sh --no-build --plot experiments/3d/baseline_short/*.json
```

Explicit config paths replace the script's default list. Relative config paths
are resolved from the repository. Each `NAME.json` owns `outputs/NAME/`, including
its simulator `console.log`, status, frozen inputs, `records/`, and optional
`plots/`. Existing outputs are refused before running the queue; the batch stops
on the first failed simulation or plot. Follow a run with `tail -f` on its
`console.log`.

## Build and run

The standard `scripts/build.sh` enables OpenMP by default, including viewer builds.
Pass `-DAPPLE_ENABLE_OPENMP=OFF` for a serial build. Direct CMake configuration
still defaults to serial unless `-DAPPLE_ENABLE_OPENMP=ON` is supplied. Launch
scripts and the managed experiment worker default to four threads, while honoring
an explicit `OMP_NUM_THREADS`/`OMP_DYNAMIC` environment setting.

To select an explicit OpenMP build tree:

```bash
BUILD_DIR=/home/clompa/spaces/AppleSplash/AppleSplash_openmp/build-openmp \
  /home/clompa/spaces/AppleSplash/AppleSplash_openmp/scripts/build.sh -DAPPLE_ENABLE_OPENMP=ON
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE \
  /home/clompa/spaces/AppleSplash/AppleSplash_openmp/build-openmp/dam_break \
  /home/clompa/spaces/AppleSplash/AppleSplash_openmp/experiments/profiling/06_dam_break_circle_3s.json \
  /home/clompa/spaces/AppleSplash/AppleSplash_openmp/outputs/my_openmp_run
```

Independent particle loops parallelize geometry construction, continuity rates,
pressure velocity corrections, pressure coefficients, warm histories and both
XSPH passes when smoothing is enabled. Grid
construction, neighbor traversal within a particle, convergence sums, contact,
and body reaction accumulation retain serial order. Calls with fewer than 512
particles use the serial path. Worker exceptions propagate after joining the
team. Run metadata records the backend and runtime thread limit; provenance
records the CMake option and optimization flags. Temporary phase-timing tools
are under `/home/clompa/spaces/AppleSplash/AppleSplash_openmp/artifacts/profiling/`.

Requirements: CMake 3.18+, a C++17 compiler, Eigen, OpenSSL Crypto development headers
(`libssl-dev` on Debian/Ubuntu), Bullet 3.24 with its double-precision libraries,
and network access on the first build to obtain the pinned nlohmann/json header. No graphics libraries are needed
for the headless simulator.

```bash
./scripts/build.sh
./scripts/run_experiment.sh --plot experiments/reference_cases/dam_break.json outputs/my_dam_break
```

On Debian/Ubuntu, `libbullet-dev` provides the required `*-float64` libraries.
Alternatively, pass `-DBULLET_SOURCE_ROOT=/path/to/bullet3` to `scripts/build.sh`
for a Bullet 3.24 checkout; CMake builds its CPU libraries in double precision.
For machine-local dependency paths shared by headless and viewer builds,
`scripts/build.sh` optionally loads `build/deps/local-dependencies.cmake` as a
CMake initial-cache file. This file is ignored by Git. Explicit command-line
`-D` arguments take precedence. Without it, normal system dependency discovery
is unchanged. This avoids configuring Bullet in `build/` but losing its path
when a viewer launcher creates `build-viewer/`.
The adapter uses Bullet's planar convex collision algorithms, XY translation and
Z rotation. No GUI or PyBullet dependency is required.

Three-second presentation scenes and short smoke cases are in
`experiments/reference_cases/bullet_presentation/`. For example:

```bash
python3 scripts/experiment.py run dam_break_bullet_circle
python3 scripts/experiment.py run dam_break_bullet_rectangle
./scripts/view_experiment.sh outputs/dam_break_bullet_rectangle/records
uv run --locked python scripts/video.py outputs/dam_break_bullet_rectangle/records \
  --view tank --out outputs/dam_break_bullet_rectangle/analysis/demo.mp4
```

Video export defaults to `--view all`, including every escaped droplet. For slides,
`--view tank` fixes the camera on the tank and labels the off-camera fluid count.
It changes presentation only; recorded particle/body trajectories are preserved.

The scenes retain the 1.3 Akinci offset and the existing pressure solver settings.
The circle uses density 1200 kg/m³ and a smaller maximum timestep; the rectangle
uses 600 kg/m³. These are demonstration choices, not a buoyancy validation. Adjust
`scene.objects[0]` for position, circle `radius` or rectangle `size`, angle,
initial velocities, density and motion mode. Tank solid walls extend outwards;
the configured inner tank faces and open top are preserved.

`rigid_contact` controls `enabled`, `restitution`, `restitution_threshold`,
`max_solver_iterations`, `max_substeps`, `collision_margin` [m] and
`wall_thickness` [m]. Zero distances resolve to 0.01 fluid spacings and one fluid
spacing respectively; the resolved distances and Bullet version are recorded in
`metadata.json`. Rigid friction, damping and sleeping are
currently disabled. Fluid viscosity/friction and fluid-object geometric fallback
are unchanged.

Bullet contact records contain applied normal impulses and manifold depths.
`step_completed` means finite planar engine-state completion; it does not certify
constraint convergence or nonpenetration. `substeps` counts explicit solid steps,
and `solver_iteration_limit` records the configured limit rather than an inferred
number of iterations. Split positional stabilization
is separate from the physical impulse/work ledger; momentum-budget plots may
therefore show a positional contribution to angular residuals.

The launcher checks the build on each invocation; CMake recompiles only what
changed. Optional `--plot` generates plots in the run's `plots/` directory after a
successful simulation. It can be combined with `--no-build` in either order.
To skip the build check when only changing JSON parameters:

```bash
./scripts/run_experiment.sh --no-build experiments/reference_cases/dam_break.json outputs/another_run/
```

`--no-build` is accepted as the first argument by every shell script:

```bash
./scripts/view_live.sh --no-build experiments/reference_cases/dam_break.json
./scripts/view_experiment.sh --no-build outputs/my_dam_break
./scripts/run_validation.sh --no-build
./scripts/plot_experiment.sh --no-build outputs/my_dam_break
```

Validation still runs its tests and experiments; the flag skips compilation only.
Plotting already does not compile C++, so its flag is a no-op. On `build.sh`, the
flag skips the entire build command.

Build once first, and rebuild after C++ changes before using `--no-build`.
Trailing slashes are accepted. Each output directory must be new (even existing
empty directories are refused). An unsuccessful numerical run retains its
records and returns a nonzero exit code. Check `summary.json` before interpreting
plots as successful results. Interrupted runs retain status `running`.

At the end of a run, the terminal prints energy change, peak mean/maximum
compression, final/peak all-particle RMS divergence, nonconverged-step counts,
mean/maximum solver iterations, timestep range, maximum Courant number, wall
crossings, and elapsed wall time. The same aggregates are stored in `summary.json`.
Energy change is `100 * (E_final - E_initial) / abs(E_initial)`; negative means
loss and positive means gain. If the initial energy magnitude is at most 1e-12 J,
the percentage is reported as unavailable while the absolute change remains.
Timestep and iteration statistics exclude the initial zero-step CSV row; peak
field errors include it. If a step fails, final energy and divergence refer to the
last recorded state. Wall time starts at recorder setup and includes output,
but excludes building, simulation initialization, and the later source snapshot.

The build script defaults to the existing Eigen checkout at
`$HOME/spaces/libs/eigen`. Override it without editing source:

```bash
EIGEN_ROOT=/path/to/eigen ./scripts/build.sh
# Or configure CMake directly (Eigen source trees need no installation):
cmake -S . -B build -DEIGEN_ROOT=/path/to/eigen -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
./build/dam_break experiments/reference_cases/dam_break.json outputs/manual_run
```

Without `EIGEN_ROOT`, direct CMake uses an installed `Eigen3` package. An explicitly
supplied root takes precedence over the system installation. The Eigen checkout
is never modified. The JSON header is v3.11.3 with a verified SHA256; for offline
builds set `-DJSON_INCLUDE_DIR=/path/containing/nlohmann`. Use separate build trees
when switching compilers or dependency roots.

Python orchestrates experiments and analysis; physics stays in C++. `uv.lock`
pins NumPy and Matplotlib; plotting and
validation scripts use `uv run --locked`, creating `.venv` and a workspace-local
cache on demand. You can also run `uv sync --locked` yourself.

## Polyscope

```bash
# Interactive simulation: starts paused, with play / single step / reset.
./scripts/view_live.sh experiments/reference_cases/dam_break.json
# Inspect a headless experiment without rerunning its physics.
./scripts/view_experiment.sh outputs/my_dam_break
```

These scripts build into `build-viewer`, keeping graphics dependencies out of the
headless build. Polyscope v2.6.1 and its submodules are fetched automatically.
An existing checkout can be supplied with `-DPOLYSCOPE_ROOT=/path/to/polyscope`:

```bash
BUILD_DIR=build-viewer ./scripts/build.sh -DAPPLE_BUILD_VIEWER=ON \
  -DPOLYSCOPE_ROOT=/path/to/polyscope
./build-viewer/dam_viewer --live experiments/reference_cases/dam_break.json
./build-viewer/dam_viewer --replay outputs/my_dam_break
```

Polyscope requires a working OpenGL display and platform window-system development
headers. On Ubuntu the upstream docs recommend `xorg-dev libglu1-mesa-dev
freeglut3-dev mesa-common-dev`. See [upstream build instructions](https://polyscope.run/building/).

The planar view shows particles and finite tank walls. Expand the water structure
to color by relative density error, speed, divergence, or neighbor count, and to
show velocity arrows. Boundary samples can be enabled separately. Dot radius is
visual only. The initial camera frames the tank consistently; zoom/pan to inspect
escaped droplets. Live simulation uses the configured numerical timestep; “steps per
refresh” controls display speed. Live runs are **not recorded**: use the headless
runner for reproducible experiments and replay the saved frames. Replay advances
one saved frame per display refresh; it is not a real-time movie player.

## Headless video export (SSH)

Export saved particle frames to an MP4 without a display or a physics rerun.
FFmpeg must be installed on `PATH`.

```bash
uv run --locked python scripts/video.py outputs/my_dam_break
# Optional slow motion and custom output:
uv run --locked python scripts/video.py outputs/my_dam_break --speed 0.25 --out outputs/slow_motion.mp4
```

The default output is `particles.mp4` inside the experiment directory, at 50 fps
and physical playback speed. The exporter uses actual saved timestamps, holding
the latest recorded state between samples, and includes the final state. It uses
fixed bounds containing all saved particles, including escaped fluid. Existing
output files are refused. This is a 2D particle preview; surface rendering is a
separate workflow. Copy the MP4 to your local machine to play it.

## Offline water surface reconstruction

These optional tools preserve the earlier extruded-2D rendering workflow as a
starting point for ongoing 3D development. Reconstruction accepts native 3D
positions with an explicit preset, but the Blender scene/animation builders
currently support only extruded 2D tanks. Solid-object mesh/pose playback is not
implemented here; use fluid-only scenes for this baseline. The output paths in
the examples refer to historical local recordings, which are not committed.
Native-3D presets, object-sampling visualization and 3D Blender scenes are follow-up
work, separate from this tooling import.

Rendering tools live in `rendering/`, separate from the C++ solver. Install the
optional pinned dependency, then reconstruct one saved frame:

```bash
uv sync --locked --extra rendering
uv run --locked --extra rendering python rendering/rendering_pipeline.py \
  outputs/render_baseline_01/records --time 0.4 \
  --out outputs/render_baseline_01/rendering/my_surface
```

Use an available completed run and a **new** output directory. `--time` selects
the nearest saved timestamp, without interpolation. The default preset targets
our coarse 0.025 m sampling: eight depth layers represent a 0.2 m extrusion.
It produces `particles.vtk`, `water.obj`, a tool log, and JSON settings/provenance.
These are extruded 2D dynamics; the simulator and its records remain unchanged.

`extrusion.py` converts XY positions to cell-centred XYZ layers.
`reconstruction.py` accepts finite 3D positions independently of their source.
`rendering_pipeline.py` coordinates record loading, optional extrusion, and
reconstruction. A `native_3d` preset omits `extrusion` and expects CSV `id,x,y,z`
columns; this path is currently checked with synthetic data, not a 3D solver.

All preset lengths are **metres**; the wrapper converts smoothing length and
cube size to the CLI's particle-radius multiples. The initial radius is half the
coarse fluid spacing; the baseline has no mesh smoothing. This is a visualization
preset, not a physical calibration: threshold/kernel choices round surfaces and
can change apparent volume or extend meshes beyond walls. Use a separate preset
for different particle sampling. No Blender scene is created at this stage.

Focused checks: `.venv/bin/python -m unittest discover -s tests -p test_rendering.py`.

### Mesh sequence inspection in Polyscope

Reconstruct a short interval first, then omit `--end`/`--stride` to process the
whole recording. Sequence selection uses actual saved timestamps; `--stride`
keeps every Nth saved frame and always includes the last sample in the interval.
There is no particle or mesh interpolation.

```bash
uv sync --locked --extra rendering
uv run --locked --extra rendering python rendering/rendering_pipeline.py \
  outputs/render_baseline_01/records --sequence --end 0.4 --stride 5 \
  --out outputs/render_baseline_01/rendering/my_short_sequence
uv run --locked --extra rendering python rendering/mesh_viewer.py \
  outputs/render_baseline_01/rendering/my_short_sequence
```

Each new sequence owns `sequence.json` and a directory per mesh with its particles,
settings, input hashes and tool log. Progress is recorded after every completed
mesh. A failure/interruption retains partial results with `failed`/`running`
status; replay accepts completed sequences. Existing output directories are
refused. The index uses relative artifact paths, so a completed sequence can be
copied to another machine for viewing without the original simulation records.

The Python viewer is independent of the C++ particle viewer. It offers play/pause,
previous/next frame, a frame slider, speed control, mesh edges and prepared-particle
overlays. It replaces the mesh as triangle connectivity changes, holding only one
active mesh. Playback follows elapsed physical time and may skip samples on slow
machines; single-step to inspect every frame. The camera stays fixed until moved
or refitted. The initial camera fits the tank; **Fit all** includes escaped fluid,
which may extend far outside it. Depth connectors are extrusion outlines, not
simulated front/back walls. No rigid objects exist in the current records.

Useful checks, screenshots, and initial display options:

```bash
uv run --locked --extra rendering python rendering/mesh_viewer.py SEQUENCE --check
uv run --locked --extra rendering python rendering/mesh_viewer.py SEQUENCE --smoke --backend openGL3_egl
uv run --locked --extra rendering python rendering/mesh_viewer.py SEQUENCE --frame 4 --screenshot NEW_IMAGE.png --backend openGL3_egl
uv run --locked --extra rendering python rendering/mesh_viewer.py SEQUENCE --particles --edges --fit all
```

Interactive use needs a working OpenGL display. The explicit EGL backend supports
headless graphics checks on compatible Linux drivers; `--check` needs no graphics
context. Screenshot outputs must be new. These tools inspect existing geometry;
they do not run physics or create a Blender scene. Video encoding remains a later
step after sequence inspection.

### Minimal Blender scene (one frame)

Use Blender's bundled Python to create a scene from an already reconstructed frame:

```bash
blender --background --python-exit-code 1 --python rendering/blender_scene.py -- \
  outputs/render_baseline_01/rendering/mesh_sequence_full/frame_000020 \
  --out outputs/render_baseline_01/rendering/my_blender_scene
```

The output directory must be new. By default this saves `scene.blend` without
rendering. Add `--render` to also produce `image.png`; `--samples` sets Cycles
samples (default 32). `status.json` records `creating_scene`, `scene_ready`,
`rendering`, `completed` or `failed`. Keep a terminal log when launching a detached
job; a killed/crashed process may leave its last status unchanged.

`create_scene()` builds the physical bottom/side walls, fixed camera, broad light
and opaque materials. `load_water_mesh()` changes only water geometry, and
`render_image()` renders the current scene. These functions can be reused by a
later animation driver; this CLI currently handles one extruded-2D frame only.
There are no front/back walls, transparent water, scripted motion or physics
reruns. Simulation XYZ is rotated to Blender `(x, -z, y)` consistently. The first
image is for geometry inspection, not final water appearance. Scene creation
checks cover saved-mesh size, recorded time and camera framing; inspect the actual
render before proceeding to animation.

### Blender animation from cached meshes

The animation driver reuses `blender_scene.py`: create the scene once, replace
only water geometry, render numbered PNGs, then encode an MP4 with system FFmpeg.
Check representative geometry without rendering before launching the full job:

```bash
blender --background --python-exit-code 1 --python rendering/blender_animation.py -- \
  outputs/render_baseline_01/rendering/mesh_sequence_full \
  --out outputs/render_baseline_01/rendering/my_animation_check --check
blender --background --python-exit-code 1 --python rendering/blender_animation.py -- \
  outputs/render_baseline_01/rendering/mesh_sequence_full \
  --out outputs/render_baseline_01/rendering/my_animation
```

Use fresh output paths. Default settings are 50 fps, 32 Cycles samples and 1280×720,
with the same opaque materials and tank-focused camera as the still scene. Actual
saved times select the most recent mesh for each movie time; faces are never
interpolated. The endpoint image is included, so this 3-second recording produces
151 images and a 3.02-second video. High splashes and escaped particles may leave
the fixed view; the complete geometry remains available in Polyscope.

`frame_mapping.json` records movie times, saved times and mesh paths. `status.json`
tracks completed images, then `encoding` and `completed`/`failed`. The saved
`scene.blend` contains the initial scene, not an embedded mesh-sequence animation;
the driver supplies those meshes during rendering. Completed PNGs remain after
failure, but automatic resume is not implemented. Long jobs should be detached
with standard output/error redirected to a log. A killed process may leave its
last status unchanged; consult that log and process state. Simulation and surface
reconstruction are not rerun.

## Configuration

Edit `experiments/reference_cases/dam_break.json`. Missing parameters use defaults, unknown keys are
errors, and each run saves a fully resolved configuration that can be rerun.

- `scene`: tank and initial fluid-block bounds; initial velocity.
- `fluid`: rest density [kg/m³], slice depth [m], gravity [m/s²], and optional
  `xsph_epsilon` in [0, 1] (default 0, disabled). XSPH is fluid-only velocity
  smoothing before the pressure solves. Epsilon is dimensionless and applied
  once per step, so its effect depends on the timestep; it is not a physical
  viscosity coefficient. The selected epsilon is recorded in config and metadata.
- `sampling`: particle spacing [m]; optional expected count as an assertion.
- `boundaries`: `sample_spacing` is an independent target distance in metres
  (default 0.01 m). `inward_offset_ratio` (default 1.3) still multiplies fluid
  spacing. Each segment uses uniform spacing no greater than the target. Refining
  the fluid does not automatically refine the boundary spacing; choose both
  explicitly. Spacing must not exceed kernel support. Resolved distances are
  recorded in run metadata. Replace the retired `sample_spacing_ratio` with its
  ratio times the old fluid spacing in metres when rerunning old configs; replay
  migrates it in memory. The 1.3 offset is a starting choice tested with support
  R=4*fluid spacing, not a universal placement or physical calibration.
- `kernel`: `cubic_spline_2d` and full support radius [m], defaulting to four spacings.
- `solver`: relative density/divergence tolerances, Jacobi relaxation, iteration
  limits, warm starts, and diagnostic support criteria. Only DFSPH is currently implemented.
  `divergence_correction` defaults to `true`. Set it to `false` for density-only
  DFSPH; density correction and geometric wall contact remain enabled. Raw divergence
  is still recorded, while disabled solver residuals and convergence are unavailable.
- `time`: duration, initial/min/max timestep [s], adaptive flag, and CFL factor.
- `particle_removal`: optional `enabled` (default false), `min` and `max` world
  coordinates [m]. An enabled box must contain the tank. Fluid outside it is
  removed after the completed coupled step; the box is not a collision surface.
  Survivors retain permanent IDs and warm-start/contact histories. Removal state
  is saved in `particle_removals.jsonl`, with cumulative `removed_*` diagnostics
  and energy totals including signed outgoing energy. Frames may have ID gaps or
  no remaining fluid; initial-count assertions still refer to initialization.
- `output`: particle-frame interval [s] and frame enable flag. Diagnostics are
  recorded at every step, including the initial state.

The block is sampled at cell centers, half a spacing from its lower bounds. Counts
along each axis are `floor(block_length / spacing)`; any unmatched remainder is
left unfilled. Particle area is spacing², and mass is rest density × area × slice
depth. The example scene has 3,000 particles and enables adaptive timestepping. The kernel support radius is distinct
from both spacing and display radius; smoothing length is half the support radius.

Solver tolerances are **fractions, not percentages**. Density stopping measures the
predicted relative density error. Divergence uses `dt * density_rate`, where the
stored rate is already divided by rest density. Each stopping mean counts the
absolute residual where accumulated pressure is active and only positive
compression elsewhere, so excess warm pressure must also be released. These are not
maximum-error guarantees or bounds on expansion. Maximum residuals and actual
post-advection density are recorded independently. Sparse particles remain in both solves; a denominator floor limits singular local
factors. The legacy exclusion-count output is always zero. Warm starts are enabled
by default. Accumulated pressure can decrease without becoming negative; Jacobi
relaxation defaults to 0.25 for the tested scenes. Warm starts reuse the complete
previous summed stiffness with timestep scaling, independently of current local
compression; signed Jacobi increments release any pressure no longer needed.
Cached stiffness is retained only while the constraint has effective support.
`solver.warm_start_min_response` (default `0.001`) compares against
`R² * (|G_i|² + sum_j |g_ij|²)` before the denominator floor, including Akinci
boundary gradients. Both histories are cleared after a rebuild if response is
at or below this threshold, and weak constraints do not save new guesses. Zero
clears exactly unresponsive constraints only. Every particle still participates
in both pressure solves; neither convergence tolerances nor pressure equations
are changed. `warm_start_history_resets` counts nonzero cached entries cleared
per timestep (the two stages count separately). This numerical history policy
prevents isolated spray from carrying large stiffness into a new neighborhood.
The numerical helpers document equation references, units, and normalization.
Full Jacobi updates were unstable in the accumulated-pressure compression test;
relaxation 0.25 is the tested default, not a universal convergence guarantee.
In 3D (support radius 2 spacings) the default relaxation is 0.5: fewer neighbours
allow a larger stable step (0.75 diverges). With 0.25 the 3D iteration count roughly
doubles and deep water stops at the iteration cap.
The retired `solver.min_divergence_neighbors` setting must be removed (or zero)
when rerunning older configurations; historical replay remains supported.

Fixed mode uses `initial_dt` (shortening only the final step). Adaptive mode bounds
step growth, velocity displacement, and gravity acceleration; it stops if a
stability bound needs a step below `min_dt`. A shortened final step may be below
`min_dt`. CFL is a heuristic, not a guarantee of stability; `courant_number` records
the actual final-speed displacement ratio for both modes.

## Records and analysis

A run contains `config.json`, `metadata.json`, `summary.json`, `diagnostics.csv`,
`frames.csv`, and sampled particle CSVs. The shell runner also saves a source
snapshot and `provenance.json` with source/binary SHA256 hashes, compiler/build
settings, and the Eigen commit. The snapshot is collected after the run; avoid
editing source while an experiment is running. Direct binary runs do not capture
the source snapshot. Dependencies are referenced, not copied into every run.

Recorded quantities include energies, signed/absolute density error, positive
compression, divergence, density rate, bulk-only statistics, solver residuals and
iteration counts, timestep, mass, momentum, center of mass, wall contact impulses,
contact energy changes, and runtime. Empty bulk populations produce blank values,
not fabricated zeros. Frames contain stable IDs, positions, velocities, densities,
divergence, support estimates, and neighbor counts.

```bash
# Compare experiments using their physical timestamps (separate panels per run).
./scripts/plot_experiment.sh outputs/run_a outputs/run_b --out outputs/comparison
./scripts/run_validation.sh
# Optional longer repeat of the same validation cases:
./scripts/run_validation.sh --duration 1.0
```

The validation suite runs a static tank and coarse, half-timestep, finer-spacing,
and adaptive dam breaks. It writes numerical results and plots, and fails on
nonconvergence, detected wall crossing, excessive compression/energy growth, or
large hydrostatic kinetic energy. Center-of-mass differences are reported rather
than presented as proof of convergence. The default suite lasts 0.5 s and does
not exercise every later impact or spill event.

## Physical assumptions and limitations

- Unit-depth 2D slice by default; no air, physical viscosity, or surface tension.
  Optional rigid circles/rectangles and XSPH velocity smoothing are supported.
- Compression-only pressure: the method does not try to force the free surface to
  rest density or suppress all expansion. Low surface density is not by itself a
  failure. “Bulk” is a support-based diagnostic heuristic, not an exact surface detector.
- Single-layer boundary samples use Akinci Eq. 4 normalization, named `volume`
  in code but measured in m² with the 2D kernel. Stationary boundary terms enter both DFSPH
  projections consistently.
- Frictionless, zero-restitution wall contact constrains normal velocity inside
  the iterative solves. It is separate from SPH pressure and logged explicitly;
  positions are never clipped. Contact is dissipative. Finite wall segments permit
  particles to spill over the open top; particles are not removed. Exterior flow
  beyond the finite walls is not physically validated in this baseline.
- `wall_penetration_max` means depth beyond a finite wall during a detected swept
  crossing, not distance outside the tank. `mass_outside_tank` records escaped
  fluid separately. Total mass remains fixed even after spill.
- DFSPH and integration can dissipate energy without physical viscosity. Projection
  energy changes include any interleaved contact work; `contact_delta_ke` is a
  subset, so do not add it to those changes a second time. Contact counts measure
  projection applications, not unique physical collisions. Momentum of the fluid
  alone is not conserved under gravity or wall forces.

Numerical formulas and assumptions are documented beside the implementation.
Validation runs save measured results and plots in their output directories.

## Wall dissipation diagnostics

```bash
./scripts/run_wall_tests.sh --no-build --out outputs/wall_tests_repeat
```

This runs paired short/long-tank dam breaks, gravity-free normal impact at three
timesteps, a free-translation control, and near-wall/free tangential translation.
It also analyzes retained reference experiments and writes a report and comparison
plots into the new output directory.

## Energy-loss investigation

The investigation records separate density/divergence budgets, tolerance and
resolution tests, and analysis of retained reference runs. Run it with:

~~~bash
./scripts/run_energy_investigation.sh --no-build --out outputs/energy_investigation_repeat
~~~

## Static Akinci validation snapshot

The committed experiments use gravity, no physical viscosity or surface tension,
and unchanged DFSPH tolerances, relaxation and iteration cap. All six longer runs
completed with converged solves and no detected finite-wall crossings:

| Experiment | Duration | Mechanical energy change | Peak actual compression |
|---|---:|---:|---:|
| 07 hydrostatic, 1 ms | 5 s | -2.370% | 0.0196% |
| 08 hydrostatic, 0.5 ms | 5 s | -2.374% | 0.0189% |
| 03 coarse dam, 1 ms | 3 s | -48.493% | 0.304% |
| 04 coarse dam, 0.5 ms | 3 s | -43.413% | 0.084% |
| 05 finer dam, 0.5 ms | 3 s | -48.545% | 0.386% |
| 06 representative adaptive dam | 3 s | -53.316% | **1.492%** |

The representative case exceeds the 1% maximum-compression regression criterion,
despite meeting mean-residual stopping criteria. Energy loss is largely associated
with divergence correction. Refinement is not monotonic and these measurements
are not proof of convergence or physical calibration. Fixed coarse/fine dam cases
reach displacement Courant numbers about 0.65/0.71; CFL is a heuristic.

Five-second hydrostatic kinetic energy decreases to 0.58/0.51 J without reaching
exact rest. Geometric contact remains enabled and measured independently; zero
detected crossings alone is not evidence for pressure-only containment. Escaped
particles remain simulated and can dominate late kinetic energy, so analysis
reports split the last saved frame into inside/outside populations.

For the derivation and reproducible placement diagnostics:

```bash
cmake --build build --target boundary_profile
uv run --locked python scripts/boundary_density_profile.py --out outputs/new_wall_profiles
uv run --locked python scripts/offset_experiment.py --out outputs/new_offset_comparison
```

These tools measure alternative placements; they never alter production defaults.
The chosen default was reviewed after static diagnostics and controlled dynamics.
Reaction impulse/torque accounting and dynamic circles are subsequent milestones.

## Reusing prepared water

A water-only run with `output.save_water_state: true` writes `records/water_state.json`
after successful completion without outflow. A new scene can set `scene.water_state`
to that file (relative to its config). It loads positions and velocities, checks matching
tank/material/resolution and rejects overlap with new solids. Time and solver histories
start fresh; bodies use the new scene config. This is physical initial data, not a full
simulation checkpoint, and saving alone does not establish that water is settled.

See [the water-state walkthrough](operator_learning/WATER_STATE.md) for commands,
compatibility rules and a short guide to the implementation. Existing scenes keep their
ordinary lattice initialization when the new option is omitted.
For dataset generation and the GAOT surrogate, see
[operator_learning/README.md](operator_learning/README.md). It describes the code,
external data requirements, training and evaluation commands.
