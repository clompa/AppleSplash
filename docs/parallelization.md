# CPU parallelization study

Exploration on 2026-11-11. The production solver and build configuration are
unchanged by this study. A separate OpenMP prototype shows that the current readable DFSPH
implementation can use several CPU cores without changing its numerical update.

## Project and solver map

The current implementation is a C++17/Eigen 2D fluid solver with stationary tank
boundaries. Rigid apples and two-way coupling in PROJECT_MANIFEST.md are future
work. `src/config.*` handles validated configuration; `src/neighbors.*` supplies
an ordered cell grid; `src/simulation.*` owns physics; `src/output.*` records
experiments. `apps/run.cpp` and `apps/viewer.cpp` share the simulation library.
Parallelizing that library would benefit both headless and live simulation.

`Simulation::step()` performs these dependent phases:

1. Choose the timestep from the previous state and apply gravity to velocity.
2. Project predicted density using the current geometry.
3. Advect positions and check finite-wall crossings.
4. Rebuild fluid neighborhoods and geometric quantities at the new positions.
5. Project velocity divergence, check finite velocities, and advance time.

The boundary grid is built once. Fluid geometry is built at initialization and
once per step after advection, and reused throughout each iterative projection.
Geometry contains density ratio, area-weighted gradients, their sum, and the
inverse projection diagonal. Boundaries contribute to the gradient sum but have
no velocity degrees of freedom in the diagonal's neighbor-square term.

Both projections call `project(dt, density)`. Density uses the positive residual
`max(s_i + dt*d_i - 1, 0)`; divergence uses `max(dt*d_i, 0)` and excludes sparsely
supported particles from its stopping average and coefficients. Here `s_i` is
relative density and `d_i` is relative density rate. Each iteration computes all
coefficients before gathering neighboring coefficients to update velocity.
Wall velocity constraints run before every rate/residual evaluation.

These are Jacobi updates. An individual particle gathers from shared read-only
arrays and writes its own result. Iterations and timesteps remain sequential,
but work across particles within each phase can run concurrently.

## Parallel work and dependencies

| Work | Parallelization strategy | Constraint |
|---|---|---|
| Fluid grid construction | Keep serial initially | Shared map insertion and cell vectors cannot be mutated concurrently as written |
| Neighbor queries and geometry | Parallel outer particle loop | Build grid and resize outer arrays first; each worker owns its particle's vectors |
| Density-rate evaluation | Parallel outer particle loop | All velocity updates must finish before neighbor velocities are read |
| Eligibility | Keep serial initially | `vector<bool>` packs bits; concurrent writes to different indices can race |
| Coefficients | Parallel outer particle loop | Complete residual evaluation first |
| Velocity correction | Parallel outer particle loop | All coefficients must be available; only velocity `i` is written |
| Wall contact | Keep serial initially | Updates shared contact count, energy, and impulse |
| Residual mean/max | Keep serial initially | Preserve the original floating-point sum and stopping decisions |
| Gravity and advection | Optional later | Advection's shared crossing-depth statistic needs a max reduction |
| CFL, energy, recording | Keep serial initially | Reductions/output; measure before adding overhead |

No per-particle mutexes or atomic velocity updates are required. In particular,
the correction loop does not read neighbor velocities: it reads the completed
coefficient array. In-place velocity updates are therefore safe in that phase.
Do not fuse coefficient calculation and correction into one unsynchronized loop.
Barriers are also required between contact, rate evaluation, residual evaluation,
and the next correction.

Concurrent const queries against the completed `std::map` are suitable; outer
vector resizing or grid rebuilding during those queries is not. Preserve the
existing neighbor traversal order to preserve each particle's arithmetic order.
Grid cell validation can throw, and allocations can fail: a production OpenMP
path must catch worker exceptions inside its region and rethrow after joining.
A throw cannot simply unwind across an OpenMP parallel region.

## Temporary experiment

The prototype adds exactly four `omp parallel for schedule(static)` directives:
geometry, rate evaluation, coefficient construction, and velocity correction.
It retains the serial contact pass, eligibility, sums, grid build, and integration.
This intentionally preserves numerical behavior before attempting further changes.

The benchmark uses `configs/dam_break.json`, shortened to 0.3 simulated seconds
for the 3,000-particle case and 0.05 seconds for the 12,000-particle check.
For the larger case it halves spacing and support radius together and removes
the expected-count assertion. All other solver/time settings remain unchanged.
Only `Simulation::step()` is timed: initialization, normal recorder/viewer work,
and the benchmark's binary trajectory writes are excluded.

Machine: Intel Core Ultra 7 258V, eight cores reported by Linux; GCC 13.3,
`-O3 -DNDEBUG -std=c++17`, with `-fopenmp` for the prototype. OpenMP settings:
`OMP_DYNAMIC=FALSE`, `OMP_PROC_BIND=TRUE`, `OMP_PLACES=cores`, and thread counts
1, 2, 4, 8. The serial executable uses normal OS scheduling. These are local
wall-clock observations, without frequency control or machine isolation.

For 3,000 particles, each run took 300 steps. Median solver wall times across
three repetitions:

| Execution | Seconds | Speedup over serial |
|---|---:|---:|
| Original serial | 10.119 | 1.00x |
| OpenMP, 1 thread | 10.218 | 0.99x |
| OpenMP, 2 threads | 4.933 | 2.05x |
| OpenMP, 4 threads | 2.944 | 3.44x |
| OpenMP, 8 threads | 4.382 | 2.31x |

All 15 runs had identical state hashes, 17,908 total density iterations,
9,602 divergence iterations, and zero nonconverged steps. Four-thread timings
ranged from 2.914 to 4.010 seconds; uncontrolled scheduling/thermal effects make
these approximate speedups. Eight threads were consistently slower than four.
Synchronization costs and heterogeneous core speeds are plausible contributors;
the experiment does not isolate the cause.

The single larger check (12,000 particles, 50 steps) took 22.044 seconds serial
and 14.353 seconds with four threads (1.54x). Both had identical state hashes,
4,104 density iterations, 5,316 divergence iterations, and **one nonconverged
step**. The unchanged 200-iteration cap was insufficient for this finer scene.
This case is a performance/equivalence observation, not a validated physical run.
A longer larger-scene timing was stopped to keep this feasibility study bounded.

Reproduction sources, input configuration, and individual measurements are saved
locally in `outputs/parallelization-study/` (git-ignored), with compile/run
instructions in its README. The binaries and large trajectory dumps remain in
`/tmp/applesplash-parallel-study/`. The normal build's physics and experiment
workflow CTest cases both passed. The existing physics suite also passed against
the four-thread prototype using matching snapshot headers and recording code.

For trajectory comparisons the harness writes every step's positions, velocities,
density ratios/rates, divergence, time, timestep, projection iterations and final
mean residuals, contact count/energy/impulse, and crossing depth. Timing fields
are excluded. Matching hashes establish agreement for these sampled runs on this
compiler and machine; they are not a proof of race freedom or of physical accuracy.
Longer splash/spill and wall-impact cases still need validation before adoption.

A separate `-pg`/gprof serial run attributes roughly 43% of sampled self time
to `update_rates`, 44% to `project` itself, 5% to neighbor queries, 4% to wall
constraints, and 4% to geometry itself. Optimizer inlining and sampling limit
precision, but this supports prioritizing the iterative particle loops over
rewriting the grid. `perf` was unavailable for the running kernel.

Concurrent workspace changes added projection contact-energy diagnostics and an
operator audit during the study. The benchmark uses the earlier captured solver;
these unrelated changes were left intact. Reproduction artifacts include the
matching simulation header so the snapshot does not depend on later API changes.

## Recommended implementation

Start with optional OpenMP linked to `apple_sim` through CMake's imported
`OpenMP::OpenMP_CXX` target, retaining a buildable serial path and a selectable
thread count. Keep the existing formulas, solver ordering, contact model,
tolerances, and neighbor traversal. Adding a different discretization or warm
starting would make performance and correctness comparisons harder to interpret.

Keep global residual and contact sums in their original order initially. An
ordinary parallel sum can change roundoff and push a solve across its stopping
tolerance, changing iteration counts and later trajectories. A later deterministic
reduction can compute per-particle contributions in parallel and sum in particle
order, or use a fixed partition/tree if thread-count reproducibility is sufficient.

A first production version should also avoid repeated allocations of projection
scratch arrays and allow a serial cutoff for small scenes. The prototype creates
separate parallel regions for its loops. If profiling shows synchronization costs,
consider a persistent team within a projection, with explicit phase barriers and
single-thread convergence decisions. That refactor is more intrusive and should
follow measurements of the simpler version.

Only replace the ordered grid or nested neighbor vectors if they become a measured
bottleneck. Flat cell ranges/neighbor arrays can improve locality, but preserving
stable IDs and deterministic traversal needs care. More invasive layout changes,
SIMD, and GPU execution are separate follow-up experiments.

Before adoption, run existing physics/workflow tests with the serial build and
1/2/4/8 threads, add direct serial/parallel trajectory comparisons, then repeat
longer dam-break, wall-contact/corner, sparse-particle, adaptive, and spill cases.
Compare convergence flags, iterations, density/divergence, energy/momentum,
contact accounting, and wall crossings. Benchmark both solver-only and complete
recorded runs, since per-step diagnostics and flushed CSV output remain serial.
A race detector supporting the selected OpenMP runtime would provide additional
coverage; it was not run in this study.

## External context

The original [DFSPH publication](https://animation.rwth-aachen.de/publication/054/)
describes the two pressure constraints. The maintained
[SPlisHSPlasH DFSPH implementation](https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/blob/master/SPlisHSPlasH/DFSPH/TimeStepDFSPH.cpp)
uses OpenMP particle loops and reductions. It has additional features and a
different phase ordering; it supports the feasibility of CPU parallelization,
not numerical equivalence with this educational implementation.
