# Validation observations

These are local regression measurements from the first implementation. They do
not establish agreement with laboratory dam-break data or spatial convergence.

## Automated checks

`ctest --test-dir build --output-on-failure` passes. The numerical executable
checks kernel normalization and finite-difference gradients, neighbor search
against brute force, configuration validation and derived mass/count, regular
wall initialization, uniform free fall, compression residual reduction and fluid
momentum exchange, honest iteration-cap reporting, dam-break containment,
finite-wall spill behavior, a contact-roundoff regression, adaptive timestep
bounds, and particle recording/replay round trips.

`./scripts/run_validation.sh` produces five 0.5-second experiments: coarse and
finer dam breaks, a halved timestep, a static tank, and adaptive time stepping.
It saves its exact generated configs, diagnostics, source snapshots, plots,
summary criteria and center-of-mass comparisons under `outputs/validation...`.
Mean and maximum density error are deliberately separate: a small mean projection
residual does not guarantee a small maximum measured density error.

## Full 2-second example

The shipped `configs/dam_break.json` uses 3,000 particles, 0.01 m spacing, a 0.04 m
kernel support radius, an initial/maximum timestep of 0.001 s, adaptive CFL 0.4,
relative mean projection tolerances of 1e-5, relaxation 0.5, and a 200-iteration cap.

Local run: `outputs/dam_break_adaptive_checked`.

| Measurement | Observed value |
|---|---:|
| Steps to 2 s | 2,595 |
| Nonconverged density / divergence steps | 0 / 0 |
| Detected finite-wall crossings | 0 |
| Maximum positive measured density error | 0.448% |
| Maximum density / divergence iterations | 98 / 69 |
| Actual timestep range, including final shortened step | 0.0001137–0.001 s |
| Maximum final-speed Courant number | 0.444 |
| Mechanical energy change / initial energy | -36.27% |
| Maximum mass outside tank / total mass | 10.5 / 300 kg |

Pressure corrections can increase speed within a step, so the measured final-speed
Courant number can exceed the bound computed at step start. The bound is a
heuristic, not a strict post-projection guarantee. All particles, including spilled
ones, remain in the mass and energy totals.

The earlier fixed-0.001 s comparison (`outputs/dam_break_checked`) also completes
2,000 steps with converged projections and no detected crossings, but reaches a
Courant number of 0.929, 1.17% peak compression and -39.06% energy change. This is
why the shipped example enables adaptive steps and does not allow growth above
the tested initial timestep.

The energy loss is substantial even with zero physical viscosity. It must not be
presented as energy conservation or physically calibrated dissipation. The logs
separate density-projection, divergence-projection and contact kinetic changes so
this can be investigated. Contact work is already included in projection energy
changes. The smaller timestep's different trajectory is also a reason to compare
observables over time, rather than assume the visually plausible run is accurate.

## Visualization

Both initial live-state rendering and recorded replay rendered successfully using
Polyscope v2.6.1's EGL backend on Mesa. Initial/final particle plots and diagnostic
plots were visually inspected. The session's desktop X11 display did not grant
authorization, so interactive mouse/keyboard use through a desktop window was not
verified here. Live and replay UI code compile, and the same callbacks run in the
EGL smoke-render path.

For another headless rendering check (EGL must be available):

```bash
./build-viewer/dam_viewer --smoke configs/dam_break.json outputs/initial.png
./build-viewer/dam_viewer --replay-smoke outputs/dam_break_adaptive_checked outputs/replay.png
```

The viewer initially frames the tank. Escaped particles can be inspected by
zooming/panning; plotting uses the same tank bounds and labels outside counts.
