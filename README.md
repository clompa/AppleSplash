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

## Build and run

OpenMP is optional and defaults to off. Enable it in a separate build tree:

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

Requirements: CMake 3.18+, a C++17 compiler, Eigen, Bullet 3.24 with its
double-precision libraries, and network access on the first build to obtain the pinned nlohmann/json header. No graphics libraries are needed
for the headless simulator.

```bash
./scripts/build.sh
./scripts/run_experiment.sh --plot experiments/reference_cases/dam_break.json outputs/my_dam_break
```

On Debian/Ubuntu, `libbullet-dev` provides the required `*-float64` libraries.
Alternatively, pass `-DBULLET_SOURCE_ROOT=/path/to/bullet3` to `scripts/build.sh`
for a Bullet 3.24 checkout; CMake builds its CPU libraries in double precision.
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
- `output`: particle-frame interval [s] and frame enable flag. Diagnostics are
  recorded at every step, including the initial state.

The block is sampled at cell centers, half a spacing from its lower bounds. Counts
along each axis are `floor(block_length / spacing)`; any unmatched remainder is
left unfilled. Particle area is spacing², and mass is rest density × area × slice
depth. The example scene has 3,000 particles and enables adaptive timestepping. The kernel support radius is distinct
from both spacing and display radius; smoothing length is half the support radius.

Solver tolerances are **fractions, not percentages**. Density stopping measures the
mean positive predicted relative density error. Divergence stopping measures mean
positive `dt * density_rate / rest_density` over all fluid particles. These are not
maximum-error guarantees or bounds on expansion. Maximum residuals and actual
post-advection density are recorded independently. Sparse particles remain in both solves; a denominator floor limits singular local
factors. The legacy exclusion-count output is always zero. Warm starts are enabled
by default. Accumulated pressure can decrease without becoming negative; Jacobi
relaxation defaults to 0.25 for the tested scenes. Warm guesses are bounded by
current local demand, and convergence also checks release of active pressure.
The numerical helpers document equation references, units, and normalization.
Full Jacobi updates were unstable in the accumulated-pressure compression test;
relaxation 0.25 is the tested default, not a universal convergence guarantee.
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
