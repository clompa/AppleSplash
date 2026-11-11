# Wall-dissipation experiments

Run on 2026-11-07. The fluid solver and wall treatment were not changed.

```bash
./scripts/run_wall_tests.sh --no-build --out outputs/wall_tests_repeat
```

Omit `--no-build` to build first. Use a new output directory. Configurations,
per-step CSVs, particle frames, console logs, source/binary provenance, a machine-
readable `report.json`, and energy-accounting plots are saved under that directory.
The original results are in `outputs/wall_tests`. These are numerical diagnostics,
not comparisons with physical laboratory measurements.

## Energy accounting

The existing CSV is sufficient to distinguish the changes made by the implemented
operations. Cumulative quantities are:

- C: sum of `contact_delta_ke`.
- P: sum of `density_projection_delta_ke + divergence_projection_delta_ke`, minus C.
- G: kinetic-energy change from the gravity predictor, plus potential-energy change
  during advection.

Contact is already included in the two projection columns, so it must be subtracted
from their sum to avoid double-counting. The gravity predictor contribution is
computed independently from the previous total fluid momentum and mass:

    delta K_gravity = dt * gravity dot momentum_previous
                    + 0.5 * total_mass * |gravity|² * dt²

The script verifies `E(t)-E(0) = C(t)+P(t)+G(t)` at every recorded timestep. The
largest discrepancy across the new and reference runs is below 1e-10 J. G includes
the coupling of integration, gravity and advection; it should not be interpreted
as a separately calibrated physical dissipation process. This partition attributes
actual discrete operations, not what the solution would have been without them:
pressure and contact affect each other.

## 1. Move the opposite wall

Same initial 0.5 by 0.6 m fluid block, gravity, spacing 0.025 m, support radius
0.1 m, fixed timestep 0.001 s, duration 0.8 s. Only tank width changes, from 2 to 4 m.
There are 480 particles in each case.

| Tank width | Final energy change | Contact contribution | Pressure contribution, excluding contact |
|---|---:|---:|---:|
| 2 m | -6.439% (-56.846 J) | -21.466 J | -34.076 J |
| 4 m | -3.007% (-26.552 J) | -5.773 J | -19.750 J |

The trajectories have identical total energy through 0.45 s. The first saved
frame with fluid in right-wall kernel support is at 0.48 s in the short tank;
there is no right-wall support encounter in the long-tank run. This timing is
sampled at 0.02 s intervals and is not an exact geometric collision time. Both
runs still interact with the bottom and left wall, so the long tank is a control
for the opposite wall specifically, not for all walls.

The energy curves separate during right-wall interaction. The additional loss
involves both geometric contact and the pressure corrections.

## 2. Gravity-free normal impact and timestep sensitivity

A 0.3 by 0.3 m fluid block starts at [0.3, 0.3], moving at [1, 0] m/s. Spacing is
0.025 m, the kernel support is 0.1 m, and initial kinetic energy is 45 J across
144 particles. The tank is 1 by 2 m and the run lasts 0.8 s. A matching control
moves freely in a tank widened to 3 m, without encountering the right wall.

| Fixed timestep | Energy change | Contact contribution | Pressure contribution, excluding contact |
|---|---:|---:|---:|
| 0.001 s | -26.076% | -7.524 J | -4.210 J |
| 0.0005 s | -23.947% | -7.892 J | -2.884 J |
| 0.00025 s | -22.156% | -8.161 J | -1.809 J |
| Free control, 0.001 s | 0% | 0 J | 0 J |

Density tolerance remains 1e-5. The divergence tolerance is scaled in proportion
to timestep (1e-5, 5e-6, 2.5e-6) so the mean positive normalized density-rate
threshold remains 0.01 per second. Iteration cap is 200. All solves converge.

Smaller steps reduce the total loss, primarily by reducing the pressure-correction
contribution. Direct contact loss does not decrease in this sequence; it increases
slightly as the trajectory changes. The finest timestep still loses about 22%,
so these results do not establish temporal convergence or show that timestep
refinement alone removes impact dissipation. Particle spacing is not refined.

## 3. Tangential motion

With gravity disabled, the same block moves at [0, 1] m/s. Compare a block beside
the right wall (x from 0.7 to 1.0 m) against a free control (x from 0.3 to 0.6 m),
using timestep 0.001 s for 0.8 s. Neither encounters the top or bottom.

The near-wall run loses approximately 0.0000027% (1.22e-6 J); the control preserves
energy to roundoff. Neither triggers geometric contact corrections. This supports
the intended free-slip behavior for this simple tangential translation test. It
does not validate all wall geometries or prove an accurate normal impact model.

## Original 2-second dam break

The existing adaptive reference and the user's `clompa_test` have the same budget:

| Contribution | Change |
|---|---:|
| Total mechanical energy | -320.262 J (-36.274%) |
| Direct geometric contact | -50.490 J |
| DFSPH corrections, excluding contact | -269.450 J |
| Gravity predictor plus potential-energy change | -0.322 J |

About 16% of the net loss occurs directly in contact operations and about 84%
in the remaining pressure corrections. The pressure budget includes all fluid
and wall neighborhoods; these logs cannot attribute it spatially to the wall
alone. The interaction tests nevertheless show that normal wall encounters
increase loss. They do not show that the measured dissipation is realistic.

The next numerical investigation should examine the joint pressure/contact
boundary treatment and resolution sensitivity. Changing a bounce coefficient
alone would not address the dominant pressure-correction contribution in the
original dam break.

## Retained outputs

Preliminary failed development runs, superseded validation suites, and smoke
screenshots were removed. Kept: `clompa_test`, `dam_break_checked`,
`dam_break_adaptive_checked`, `validation`, and `wall_tests`.
`outputs/cleanup_manifest.json` records the removed names, sizes, and compact
configuration/status records. No user experiment was deleted.
