# Energy-loss investigation (2026-11-11)

## Conclusions

The original dam break loses most energy during the divergence stage. Tightening
solver tolerances alone produces a modest improvement in the controlled impact.
Particle refinement changes the division of loss between contact and pressure,
without a monotonic improvement at fixed timestep. A smaller timestep at the
finest spacing helps, but substantial loss remains. These are sensitivity results,
not established temporal/spatial convergence or a calibrated physical wall model.

No physical or numerical behavior was changed. The only simulation additions are
per-stage contact-energy counters. The controlled baseline reproduces the previous
energy result exactly. Existing user experiments, including long_tmp_test and
configs/long_dam_break.json, were preserved.

## Audit of the implemented equations

Reference: Bender & Koschier (2015), Algorithms 1–3 and the static-boundary note
following Eq. 8: https://animation.rwth-aachen.de/media/papers/2015-SCA-DFSPH.pdf

The implementation uses a rest-area density ratio s and density-rate operator B:

    s_i = sum_fluid A W_ij + sum_boundary B_b W_ib
    d = B v
    D_i = squared norm of row i of B
    delta v = -transpose(B) c

The fluid-fluid gradient is antisymmetric. Fixed boundary samples contribute to
the self gradient but have no velocity degrees of freedom in the row-norm sum.
This agrees with the stationary-boundary modification. Density correction divides
the dimensionless predicted density error by dt; divergence correction uses
(dt*d)/dt. These factors agree with the paper after normalization by rest density.
There is no evident sign, gradient, or missing timestep factor in these operators.

A new independent C++ audit, tests/operator_audit.cpp, numerically differentiates
the full density sum with respect to fluid positions near a tank corner, keeping
boundary positions fixed. It checks density rate against J*v and an actual pressure
correction against the numerical Jacobian transpose and row norms. Maximum errors:

- Density rate: 2.44e-10 per second.
- Velocity correction: 2.98e-11 m/s.

This rules out several local operator errors for the tested scene; it does not
validate free-surface handling, nonlinear impact trajectories, or energy accuracy.
The geometric contact projection and sparse-neighbor exclusion remain explicit
approximations beyond this operator check.

Importantly, even a mathematically exact orthogonal velocity projection can remove
kinetic energy: its loss is half the mass-weighted squared removed velocity.
Converging a pressure solve therefore does not imply conserving kinetic energy.
Our compression-only incremental solve with interleaved contact is not necessarily
that exact orthogonal projector. The observation explains why meeting residual
criteria alone cannot certify energy behavior, rather than justifying this loss.

## Density versus divergence stages in saved runs

The older CSVs include contact work in each projection's kinetic-energy change.
They do not split that contact work between stages, so the table deliberately
keeps the inclusive labels. Contact is a subset and must not be added again.

| Run | Mechanical change | Density stage, including contact | Divergence stage, including contact | Contact subset |
|---|---:|---:|---:|---:|
| Original adaptive, 2 s | -320.262 J (-36.274%) | -45.519 J | -274.421 J | -50.490 J |
| User long run, 10 s | -633.241 J (-71.723%) | -84.401 J | -553.474 J | -75.781 J |

Even assigning all contact loss to the divergence stage would leave at least
223.9 J of non-contact divergence loss at 2 s and 477.7 J at 10 s. Thus the
predominance of the divergence stage cannot be explained by its contact work alone.
These logs do not localize the pressure loss spatially to walls versus fluid bulk.

New CSV columns density_contact_delta_ke and divergence_contact_delta_ke now
allow exact per-stage subtraction. Their sum matches contact_delta_ke each step.

## Controlled sensitivity study

All cases use the same gravity-free normal-impact scene: 0.3 by 0.3 m block,
velocity [1,0] m/s, 45 J initial kinetic energy, tank 1 by 2 m, duration 0.8 s.
Baseline: spacing 0.025 m (144 particles), support four spacings, fixed dt=0.00025 s,
density tolerance 1e-5, divergence residual tolerance 2.5e-6, relaxation 0.5.
Iteration cap is 1000 to avoid confusing premature termination with parameter
sensitivity. It is a study setting, not a change to the default scene.

| Variation | Energy loss | Contact loss | Density loss excluding contact | Divergence loss excluding contact |
|---|---:|---:|---:|---:|
| Baseline | 22.156% | 8.161 J | 0.121 J | 1.688 J |
| Both tolerances 10x tighter | 21.354% | 8.447 J | 0.108 J | 1.054 J |
| Both tolerances 100x tighter | 21.124% | 8.427 J | 0.106 J | 0.973 J |
| Spacing 0.0125 m, same dt | 21.988% | 5.234 J | 0.392 J | 4.268 J |
| Spacing 0.00625 m, same dt | 24.241% | 2.979 J | 0.235 J | 7.694 J |
| Relaxation 0.25 | 22.664% | 8.085 J | 0.188 J | 1.926 J |
| Relaxation 0.75 | 21.524% | 8.225 J | 0.125 J | 1.335 J |
| Finest spacing, dt halved | 19.906% | 3.191 J | 0.414 J | 5.353 J |
| Finest spacing, dt halved, tolerances 10x tighter | 19.373% | 3.392 J | 0.426 J | 4.899 J |

At the finest spacing there are 2304 particles. When dt is halved, the divergence
residual tolerance is halved too, holding its normalized density-rate threshold
fixed; tighter-tolerance comparisons then reduce both tolerances together.

All nine cases complete with converged solves and zero detected wall crossings.
No cap is hit without convergence. The per-stage contact counters close exactly.
The largest measured peak compression is about 0.666% at finest spacing with the
larger dt; it drops to 0.327% with half dt and 0.179% with the tighter half-dt case.

These results do not support a simple explanation that the current tolerances are
merely too loose. They also show that changing resolution changes how much of the
loss is recorded in contact versus divergence, so the split from a coarse block
cannot be assumed to hold for the full dam break. Kernel support remains four
spacings; this is not a formal SPH consistency study with growing neighbor counts.

## What the long experiment adds

The long run uses the same physical scene and settings as the 2-second reference,
extended to 10 s. It completes 99,046 steps without nonconverged solves or detected
wall crossings. Much of the mechanical loss occurs during the earlier impacts,
then the rate of loss decreases.

The late-time kinetic and potential curves need care. At the last saved frame:

| Particle population | Count | Kinetic energy | Potential energy |
|---|---:|---:|---:|
| Inside tank | 2986 | 3.604 J | 236.767 J |
| Outside tank | 14 | 1894.466 J | -1885.178 J |

Some escaped particles fall hundreds of metres in this idealized open exterior;
the lowest is near y=-388.46 m and the fastest travels about 87.47 m/s. They dominate
total kinetic energy and drive the global adaptive step down (the velocity bound
is roughly 4.57e-5 s at that speed). The final shortened timestep is smaller still.
All escaped particles remain included in the global budget: their falling kinetic
energy is largely offset by negative potential energy. They do not by themselves
explain away the measured global loss, but they do make global K a misleading
indicator of motion remaining inside the tank.

A future long-time study should separately report tank and escaped populations,
or use a deliberately contained scene. Removing escaped particles without an
energy-flux accounting would invalidate the comparison. No particles were removed
here and the user's original output was not modified.

## Reproduction and outputs

~~~bash
./scripts/run_energy_investigation.sh --no-build --out outputs/energy_investigation_repeat
# Re-analyze an existing suite, or run only missing configurations:
./scripts/run_energy_investigation.sh --no-build --out outputs/energy_investigation --resume
~~~

Resume verifies saved configs before reusing runs. It updates analysis reports and
plots but does not rerun matching completed configurations. The simulations use
C++; Python only orchestrates runs and analyzes/plots results. The suite starts
from versioned configuration, not from a dependency on ignored output directories.

Main artifacts under outputs/energy_investigation:

- report.json: measurements, reference analysis, and bookkeeping checks.
- sensitivity.png: time curves and separated energy contributions.
- long_tmp_test_stages.png: long-run stage budget and global energies.
- Each case has its JSON config, log, per-step CSV, frames, and source/binary provenance.

## Next experiment

Compare a consistent alternative pressure-boundary formulation with the current
boundary-sample plus geometric-contact combination on the same normal-impact tests.
Keep leakage and density errors visible and retain the current baseline. Design
choices should be discussed before replacing the default method; no alternative
boundary scheme or energy-restoration trick was introduced in this investigation.
