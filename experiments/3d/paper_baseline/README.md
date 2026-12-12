# Paper-inspired 3D fluid baseline

Four fluid-only experiments establish a baseline before dynamic objects. Every
scene is run with divergence correction enabled and disabled. XSPH is enabled in
all four runs. Within each pair, only `solver.divergence_correction` changes.

These are controlled adaptations of Bender and Koschier's DFSPH experiments,
not exact reproductions: the paper does not provide complete scene configurations.
In particular, our simulator does not yet implement the surface-tension model
used for the published results. No surface-tension setting is silently implied
by these configs.

## Sources and page references

- Bender and Koschier, *Divergence-Free Smoothed Particle Hydrodynamics* (2015):
  [author PDF](https://animation.rwth-aachen.de/media/papers/2015-SCA-DFSPH.pdf).
- Local copy reviewed for this suite:
  [/home/clompa/spaces/AppleSplash/clompa_docs/DFSPH_paper.pdf](/home/clompa/spaces/AppleSplash/clompa_docs/DFSPH_paper.pdf).
- Akinci, Akinci and Teschner, *Versatile Surface Tension and Adhesion for SPH
  Fluids* (2013):
  [author PDF](https://cg.informatik.uni-freiburg.de/publications/2013_SIGGRAPHASIA_surfaceTensionAdhesion.pdf).

Page numbers below refer to pages in the nine-page local DFSPH PDF. They are
PDF page positions, not separately printed proceedings page numbers.

## Numerical settings explicitly reported by DFSPH

| Parameter or method | Published value | Location |
|---|---|---|
| Average density-error target | Below 0.01%, a fraction of 0.0001 | Section 4, p. 6 |
| Density error due to density-change rate | Below 0.1%, a fraction of 0.001 | Section 4, p. 6 |
| Minimum constant-density iterations | 2 | Algorithm 3, p. 5 |
| Minimum divergence-free iterations | 1 | Algorithm 2, p. 5 |
| Solver iteration scheme | Parallel Jacobi-style local updates | Sections 3 and 3.2, pp. 3-5 |
| DFSPH warm start | Reuse summed stiffness values from the preceding timestep | Sections 3.2 and 4, pp. 5-6 |
| Warm-start benefit | Approximately threefold iteration reduction in the dam break | Section 4, p. 6 |
| IISPH warm-start comparison | Previous solution scaled by 0.5 | Section 4, p. 6 |
| Default timestep policy | Adaptive CFL, dt <= 0.4 * particle_diameter / maximum_speed | Section 3.1, p. 4 |
| Kernel | Cubic spline; use the same kernel consistently for values and gradients | Section 3.4, p. 5 |
| Kernel notation | h denotes the full support radius in this paper | Section 3.4, p. 5 |
| Small-denominator protection | Clamp the denominator of Eq. 8 at 1e-6 | Section 3.2, p. 4 |
| Negative pressures | Clamp to zero | Section 4, p. 6 |
| Boundary treatment | Akinci et al. 2012 rigid-fluid coupling | Section 4, p. 6 |
| Viscosity | XSPH variant of Schechter and Bridson 2012 | Sections 3 and 4, pp. 3 and 6 |
| Surface tension in published results | Akinci et al. 2013 | Section 4, p. 6 |
| Rigid-body mechanics | Bullet, for the dynamic-body demonstration | Section 4, pp. 7-8 |
| Parallelism | OpenMP; parallel neighbourhood search of Ihmsen et al. 2011 | Section 4, p. 6 |
| Timing hardware | Two Xeon E5-2697 CPUs, 2.7 GHz, 12 cores each, 64 GB RAM | Section 4, p. 6 |

The divergence target is expressed through density change. It is not a direct
unnormalized divergence threshold in 1/s. Algorithms 2 and 3 stop using averaged
quantities; the maximum local errors reported in figures are different metrics.
The density and divergence tolerances in our configs use relative density-error
fractions. Our active-pressure residual and Jacobi relaxation remain documented
implementation choices; warm starts now reuse the complete timestep-scaled
previous summed stiffness. Matching the percentages does not make every stopping
detail identical to the paper.

The paper also reports a 1,000-sample lookup table for kernel values/gradients,
maximum local approximation error below 1e-11, and an approximately 30% performance
improvement. It observes good performance with roughly 2-20 solver iterations;
this is not a prescribed iteration cap.

## Published experiments and measurements

| Scene | Particle counts | Published comparison or setting |
|---|---|---|
| Dam-break performance, Tables 1-2 | 125,000 fluid | Radius 0.02 m; 1 simulated second; fixed timesteps 4, 2, 1, 0.5 and 0.25 ms; DFSPH, IISPH, PBF and PCISPH |
| Dam-break divergence, Fig. 2 | 125,000 fluid | Maximum local divergence error: IISPH 108.3; DFSPH 1.9 |
| Resting pillar, Fig. 4 | 80,000 fluid | Adaptive timestep capped at 5 ms; maximum local divergence error: IISPH 72.9; DFSPH 2.5 |
| Fast fluid-cube impact, Fig. 5 | 27,000 fluid | PCISPH unstable; DFSPH without divergence solver shows artifacts; full DFSPH remains stable; CFL timesteps |
| Dynamic rigid bodies in a dam break, Fig. 6 | 330,000 fluid | Several bodies dropped with different velocities; Bullet solid mechanics |
| Dragons and moving wall, Fig. 3 | 2.3 million fluid; 0.7 million boundary | Large-scene performance example |
| Canyon, Fig. 1 right | 5 million fluid; 40 million boundary | Large-scene performance example |
| High-speed complex scene, Fig. 1 left | 2.4 million fluid; 6 million boundary | Qualitative high-speed stability demonstration |

The resting pillar is a stability comparison, not an analytical hydrostatic
pressure-profile benchmark. The paper does not report its settling time or a
kinetic-energy decay curve. The direct divergence-on/off ablation is the fluid
impact, not the resting pillar. Our hydrostatic on/off pair is an additional
controlled comparison motivated by those results.

Table 1 reports average iteration counts across timesteps. DFSPH lists the
constant-density and divergence-free stages separately:

| Fixed dt, ms | DFSPH density / divergence | IISPH | PBF | PCISPH |
|---:|---:|---:|---:|---:|
| 4 | 4.5 / 2.8 | 50.5 | 105.7 | 160.0 |
| 2 | 2.1 / 1.3 | 21.4 | 42.7 | 73.9 |
| 1 | 2.0 / 1.0 | 7.3 | 13.2 | 23.9 |
| 0.5 | 2.0 / 1.0 | 2.3 | 3.4 | 6.7 |
| 0.25 | 2.0 / 1.0 | 2.0 | 2.0 | 3.0 |

Total wall-clock seconds for one simulated second, including neighbourhood search:

| Fixed dt, ms | DFSPH | IISPH | PBF | PCISPH |
|---:|---:|---:|---:|---:|
| 4 | 51.3 | 318.1 | 613.5 | 1085.7 |
| 2 | 59.4 | 267.9 | 520.7 | 1033.5 |
| 1 | 107.5 | 220.7 | 338.0 | 680.0 |
| 0.5 | 210.8 | 225.6 | 240.5 | 440.9 |
| 0.25 | 372.0 | 402.2 | 354.0 | 498.0 |

At 4 ms the reported total-time speedups are 6.2x, 12.0x and 21.2x against IISPH,
PBF and PCISPH. Solver-only speedups are 6.9x, 13.4x and 23.9x. These are same-dt
comparisons, not comparisons against each method's best timestep. At 0.25 ms PBF
has a slightly lower total runtime than DFSPH.

Table 3 gives average wall-clock seconds per timestep for the large scenes:

| Scene | Neighbour search | alpha | Non-pressure forces | Density | Divergence | Total |
|---|---:|---:|---:|---:|---:|---:|
| Dragons | 0.4 | 0.1 | 0.3 | 0.7 | 0.6 | 2.1 |
| Canyon | 1.2 | 0.2 | 0.7 | 1.9 | 1.3 | 5.3 |

### Settings the DFSPH paper does not supply

- A numerical XSPH coefficient or a physical viscosity value.
- A numerical surface-tension coefficient for its results.
- The support-radius-to-fluid-spacing ratio.
- Boundary target spacing or inward offset.
- Most tank/block dimensions, initial velocities and simulation durations.
- Numerical rigid-body masses, densities, inertia or contact material settings.
- A maximum solver-iteration budget or separate Jacobi relaxation coefficient.
- Complete per-method scene/config files for the comparison solvers.

Do not fill these gaps by treating a later library's defaults as paper values.

## Chosen baseline configuration

All lengths are metres. Coordinates are XYZ with Y up. Tank and initial fluid
minima are [0,0,0]. Tanks are open at the top and have five physical wall faces.
There are no mesh objects and no gate body; the dam block is released at t=0.

| Setting | Dam break | Hydrostatic | Provenance |
|---|---|---|---|
| Tank maximum | [6,4,2] | [1.6,3,1.6] | Project geometry choice |
| Fluid-block maximum | [2,2,2] | [1.6,2,1.6] | Project geometry choice |
| Fluid lattice | 50 x 50 x 50 | 40 x 50 x 40 | Derived from geometry and spacing |
| Fluid particles | 125,000 | 80,000 | Matches published counts |
| Duration | 1 s | 5 s | Dam matches paper timing interval; hydro is our choice |
| Frame interval | 0.05 s | 0.1 s | Project output choice; diagnostics remain per timestep |

| Shared setting | Value | Provenance |
|---|---|---|
| Rest density | 1000 kg/m3 | Project water reference |
| Gravity | [0,-9.81,0] m/s2 | Project choice |
| Initial fluid velocity | [0,0,0] m/s | Project choice |
| Fluid spacing | 0.04 m | Chosen to equal the dam benchmark's reported diameter |
| Kernel | cubic_spline_3d | Matches kernel family |
| Full support radius | 0.08 m | Current tested 3D ratio, not a reported paper value |
| Boundary target spacing | 0.04 m | Project choice, independently configured |
| Boundary inward-offset ratio | 0.6 | Existing 3D flat-wall setting |
| Resolved boundary offset | 0.024 m | 0.6 * 0.04 |
| XSPH epsilon | 0.05 | Existing project starting value; not reported by the paper |
| Density tolerance | 0.0001 | Paper percentage target in our relative-error units |
| Divergence tolerance | 0.001 | Paper percentage target in our relative-change units |
| Relaxation | 0.5 | Existing tested 3D setting |
| Minimum iterations | Density 2; divergence 1 when enabled | Paper algorithm minima |
| Maximum iterations | 2000 per projection | Project ceiling; actual counts are measured |
| Warm start | true | Same policy for both members of each pair |
| Minimum response for warm history | 0.001, dimensionless R² times the unfloored constraint diagonal | Project safeguard; not a reported paper parameter |
| Bulk support threshold | 0.95 | Diagnostic classification only |
| Adaptive time | true | CFL-based policy |
| Initial / minimum / maximum dt | 0.001 / 0.000001 / 0.004 s | Project limits; 4 ms is a ceiling |
| CFL factor | 0.4 | Paper factor; our spacing represents diameter |
| Surface tension / adhesion | Not implemented; absent from all four runs | Explicit difference from the paper |

Particle rest volume is spacing^3 and mass is rest_density * spacing^3:
each fluid particle represents 0.000064 m3 and 0.064 kg. The dam therefore contains
8 m3 / 8000 kg; hydrostatic contains 5.12 m3 / 5120 kg.

`bulk_support_threshold=0.95` classifies particles with density/rest_density >= 0.95
for bulk diagnostics. It neither excludes particles from pressure solves nor
changes convergence tolerances. Report global density statistics and the bulk
particle fraction alongside bulk-only results.

### Sampling when spacing or offset changes

The five tank faces are sampled at runtime from tank dimensions, boundary spacing
and resolved offset. Starting a run automatically creates the appropriate sample
positions and computes combined Akinci V_b using the configured kernel. No offline
sampling command is needed for this suite. Tank samples extend outward into the
solid side of the physical walls; the inward offset is measured into the solid.

Prepared mesh objects are different: their exported points already include their
own spacing and inset. Tank offset settings do not modify those points. Changing
an object's own inset or sampling distance requires preparing a new asset; merely
changing the fluid kernel causes runtime V_b recomputation, not resampling. These
four cases contain no prepared mesh assets.

## Run matrix and output ownership

### Lower-cost laptop cases

Use the five configs in
`/home/clompa/spaces/AppleSplash/AppleSplash_3d/experiments/3d/baseline_short/`
for development. They preserve the physical tank/block dimensions and solver
settings above, but use fluid spacing 0.10 m, full support radius
0.20 m and independently configured boundary spacing 0.10 m. The offset remains
0.6 spacings (now 0.06 m). Tank samples and V_b are regenerated at runtime.

| Experiment IDs | Fluid lattice | Particles | Duration |
|---|---|---:|---:|
| 01_short_dam_div_on / 02_short_dam_div_off | 20 x 20 x 20 | 8,000 | 6 s |
| 03_short_hydro_div_on / 04_short_hydro_div_off | 16 x 20 x 16 | 5,120 | 5 s |
| 05_short_hydro_div_on_xsph_off | 16 x 20 x 16 | 5,120 | 5 s |

The fifth case matches `03_short_hydro_div_on` with XSPH disabled. Config names
are numbered in the intended run order; existing historical output folders keep
their original names.

These are coarse development cases, not paper-resolution comparisons. Both
members of each pair differ only in divergence correction. Keep the original
large configs for later resolution checks; coarse results need not predict
large-case iteration counts or fine surface behavior.

The laptop dam duration is extended to six seconds because the original one-second
check missed a spray-history instability at about 1.925 s. The original paper-count
dam configs remain at one second. Both suites explicitly set
`solver.warm_start_min_response=0.001`: only cached stiffness is discarded when
`R² * (|G_i|² + sum_j |g_ij|²)` is too small. Pressure equations and participation
remain unchanged. On the original failing trajectory ordinary initial bulk/wall
response was at least 0.839, while the offending spray constraint dropped to
zero, then about 2.1e-12 before neighbors returned. The cutoff identifies nearly
unresponsive constraints; it is not a density or neighbor-count threshold.
The dimensionless response is invariant under uniform scaling at a fixed
kernel/spacing ratio; it is not guaranteed to have identical distributions for
different kernels, support ratios or dimensions. Inspect the per-step
`warm_start_history_resets` diagnostic when comparing these experiments.

The six-second divergence-off validation also exposed a separate endpoint issue:
its final remainder step is about 5.1 microseconds and adds about 36 kJ during
density projection, after energy remained controlled through the preceding step
at 5.999995 s. Convergence alone does not certify energy behavior. Keep this
endpoint anomaly visible in comparisons; it needs a separate timestep investigation.

From `/home/clompa/spaces/AppleSplash/AppleSplash_3d`, run e.g.:

```bash
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE python3 scripts/experiment.py run 01_short_dam_div_on --no-build
```

The managed launcher owns `outputs/01_short_dam_div_on/`, including its frozen
inputs, executable, source and `records/`. Existing outputs are never overwritten.

### Original paper-count cases

| Experiment ID / config stem | Scene | Divergence correction |
|---|---|---|
| paper_hydro_div_on | Hydrostatic | true |
| paper_hydro_div_off | Hydrostatic | false |
| paper_dam_div_on | Dam break | true |
| paper_dam_div_off | Dam break | false |

The disabled branch retains density correction, boundary density/pressure support,
geometric tank contact and raw divergence measurement. A disabled divergence
solver has unavailable convergence fields; it is not counted as a failed solve.

Use the same Release/OpenMP build and thread count for all cases. The current
launcher defaults to four OpenMP threads; the commands below make that explicit.
Do not rebuild or edit the inputs during a run. Existing experiment IDs are
never overwritten.

From `/home/clompa/spaces/AppleSplash/AppleSplash_3d`:

```bash
./scripts/build.sh
python3 scripts/experiment.py list
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE python3 scripts/experiment.py run paper_hydro_div_on --no-build
```

The other three IDs use the same command. For an unattended first run:

```bash
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE python3 scripts/experiment.py start paper_hydro_div_on --no-build
python3 scripts/experiment.py status paper_hydro_div_on
./scripts/view_experiment.sh outputs/paper_hydro_div_on/records
```

Each run owns `outputs/<experiment_id>/`: frozen input/executable/source provenance,
console/status files, `records/`, and later `analysis/`. Full-size simulations have
not been launched as part of preparing these configs.

## Interpretation and measurements

Record mean/max compression, signed density drift, bulk errors and bulk fraction;
RMS/max divergence; iterations, residuals and nonconverged steps; energy, centre
of mass and maximum speed; timestep distributions and runtime per simulated
second; wall-crossing diagnostics, geometric contact contributions and escaped mass.
For hydrostatic inspect late-time motion and mean support against fluid weight.
For the dam inspect front progression and the first far-wall impact. An open-rim
spill is distinct from passing through a solid wall.

These are adaptive-dt full-system comparisons. The paper's Table 1 instead uses
fixed timesteps. Also, our XSPH is applied once per step: changing adaptive step
histories changes how often smoothing is applied. Keep dt histories when comparing
energy or stability. A later common-fixed-dt pair can isolate this difference;
it is not silently included in this first four-case suite.

## Surface tension used by the paper

DFSPH cites the Akinci et al. 2013 model, separately from Akinci 2012 boundary
coupling. Its surface-tension force combines (1) distance-dependent cohesion,
including close-range repulsion, and (2) a curvature-reduction term computed
from SPH colour-field gradient normals. A symmetric density correction strengthens
the response where free-surface support is deficient. The model also offers a
separate fluid-solid adhesion force with its own coefficient.

These are non-pressure forces evaluated before the DFSPH pressure projections.
They need particle neighbourhoods, not a reconstructed surface mesh. XSPH alone
does not implement them: it smooths velocity, whereas these forces shape the
fluid-air interface and, for adhesion, its wetting interaction with solids.
The DFSPH paper names the method but does not specify its numerical strength.
Surface tension and adhesion remain a separate implementation task.
