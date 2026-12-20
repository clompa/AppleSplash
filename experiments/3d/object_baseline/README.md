# Twelve-second rigid-object experiments

This suite uses the existing approximately 10 cm sphere and apple assets with
1 cm fluid spacing. It explores two-way Akinci/DFSPH coupling and Bullet motion.
All five cases run for 12 simulated seconds, with divergence correction enabled.

| Config stem | Scene | Solid density (kg/m³) | Initial fluid particles |
|---|---|---:|---:|
| 01_object_sphere_light_drop | Sphere released above water | 900 | 9,216 |
| 02_object_sphere_heavy_drop | Identical sphere release | 1,200 | 9,216 |
| 03_object_apple_drop | Apple released above water | 900 | 9,216 |
| 04_object_apple_dam | Apple initially submerged in a dam break | 900 | 13,246 after exclusion |
| 05_object_dam_water | Matching water-only dam break | — | 13,824 |

The light sphere should eventually float; the heavy sphere should sink and
contact the floor. The apple drop demonstrates entry, rotation and flotation.
The apple dam break demonstrates transport by the water and solid-wall contact.
These expectations guide observation; this suite is not yet a calibrated
quantitative buoyancy or impact benchmark.

## Geometry and initial conditions

Coordinates are metres, with y pointing upward. Every tank and water block
starts at [0, 0, 0]. The tank is open at the top.

- Drop tank maximum: [0.24, 0.36, 0.24]; water maximum: [0.24, 0.16, 0.24].
- Each dropped object's lowest physical vertex starts 0.04 m above the water.
  Its COM is centered at x=z=0.12 m. Sphere COM y=0.25 m; apple COM
  y=0.2396104950620582 m, reflecting the apple's different COM-to-bottom distance.
- Dam tank maximum: [0.48, 0.36, 0.24]; water maximum: [0.24, 0.24, 0.24].
- The dam apple starts at COM [0.12, 0.12, 0.12], fully submerged.
- All objects start in their asset orientation with zero linear/angular velocity.

Initialization excludes fluid in and immediately around the submerged apple.
Consequently, the two dam cases share a water-block definition but have different
fluid masses. Read the retained particle count from each recording before making
quantitative comparisons.

## Shared numerical settings

| Parameter | Value |
|---|---:|
| Water density | 1,000 kg/m³ |
| Gravity | [0, -9.81, 0] m/s² |
| Fluid spacing | 0.01 m |
| Cubic-spline full support radius | 0.02 m |
| Tank sample spacing | 0.01 m |
| Tank inward-offset ratio | 0.6 (resolved distance 0.006 m into the solid) |
| XSPH epsilon | 0.05 |
| Density tolerance | 0.0001 |
| Divergence tolerance | 0.001 |
| Relaxation | 0.5 |
| Minimum density / divergence iterations | 2 / 1 |
| Maximum iterations per projection | 2,000 |
| Warm start / minimum response | enabled / 0.001 |
| Bulk support threshold | 0.95 |
| Initial / minimum / maximum timestep | 0.0005 / 0.000001 / 0.004 s |
| Adaptive CFL coefficient | 0.4 |
| Saved-frame interval | 0.02 s |

The timestep is adaptive: 4 ms is a ceiling, not a fixed integration step.
The bulk-support threshold and warm-start response cutoff serve different roles;
the latter discards cached corrections at nearly unresponsive constraints.

The prepared assets are loaded from:

- `/home/clompa/spaces/AppleSplash/AppleSplash_3d/assets/runtime/sphere/metadata.json`
- `/home/clompa/spaces/AppleSplash/AppleSplash_3d/assets/runtime/apple/metadata.json`

Their existing sample spacing is 0.005 m and their inset is 0.002 m. No resampling
is needed to run these configs. Tank offset settings do not alter asset samples.
Changing material density scales physical mass and inertia; it does not alter
the mesh, sample positions or normalized Akinci volumes. Solid-wall collision
uses the existing convex-hull proxy; the physical mesh and Akinci samples retain
the apple's shape independently.

## Particle removal bounds

All five configs enable the optional `particle_removal` section. Its world-space
box is distinct from the physical tank: it exerts no forces and affects only fluid.
Drop cases use min [-0.25, -0.5, -0.25] and max [0.49, 1.0, 0.49] m. The longer
dam tank uses the same minimum and max [0.73, 1.0, 0.49] m. The generous upper
bound leaves room for returning splashes; crossing any face removes the particle
permanently. These are explicit experiment cutoffs, not parameters from the paper.

Removal happens after a completed coupled step. The surviving particles keep
their permanent IDs and pressure/contact histories, then neighborhoods rebuild.
Far-away falling particles no longer dictate the global CFL timestep. The existing
10% timestep-growth limit still governs recovery after a limiting particle leaves.

`particle_removals.jsonl` records each removed ID, time, position, velocity, mass,
momentum, angular momentum and energy. Diagnostics and summaries include cumulative
`removed_*` totals. Raw energies describe the remaining fluid; `energy_with_removed`
and `coupled_energy_with_removed` add signed energy at removal for explicit outflow
accounting. This does not claim exact conservation across pressure, contact or XSPH.
Omitting the section, or setting `enabled` to false, disables removal.

Existing recordings remain unchanged and cannot be resumed with the new code.
Use a new managed experiment ID when rerunning a config whose output already exists.

## Relation to the paper

Section 4 and Figure 6 of Bender and Koschier (2015), listed in
`references/papers.md`, demonstrate several
rigid bodies dropped with different velocities into a 330,000-particle dam break,
using Bullet and Akinci boundaries. Our single-object dam case follows that idea
at a smaller scale. The paired sphere densities are additional controlled checks.
The paper does not report enough rigid-body parameters to reproduce its scene
exactly, and these configs do not claim to do so.

XSPH epsilon 0.05 is our choice; the paper does not provide its coefficient.
The surface-tension model used in the paper is not implemented here. Comparisons
therefore focus on coupling behavior, convergence and qualitative fluid motion.
For energy plots, keep the known short-final-remainder-step artifact separate
from conclusions about settling.

## Running and inspecting

From `/home/clompa/spaces/AppleSplash/AppleSplash_3d`:

```bash
# Run the current apple/water queue, building once, then plot each completed run.
./scripts/local_batch.sh --plot

# Run all five configs using the existing build.
./scripts/local_batch.sh --no-build --plot experiments/3d/object_baseline/*.json

# Use the existing build and run just one config.
./scripts/local_batch.sh --no-build --plot \
  experiments/3d/object_baseline/01_object_sphere_light_drop.json
```

The editable list in
`/home/clompa/spaces/AppleSplash/AppleSplash_3d/scripts/local_batch.sh` selects the
default queue (currently the apple drop, apple dam break and water-only dam break).
Config arguments replace that list. Relative paths are resolved
from the repository, and absolute config paths are also accepted.

Each config NAME.json owns
`/home/clompa/spaces/AppleSplash/AppleSplash_3d/outputs/NAME/`:

- `console.log`: simulator stdout/stderr and optional plotting output.
- `status.json`: progress and exit status; `preparation.log`: provenance setup.
- `input.json`, `simulator`, `provenance.json`, `source/`: frozen run inputs.
- `records/`: numerical diagnostics, fluid frames, object poses and frozen assets.
- `plots/`: diagnostics and qualitative snapshots when `--plot` is supplied.

Runs are sequential and existing output folders are refused. The batch stops on
the first simulation or plotting failure. Default OpenMP thread count is four;
explicit environment settings take precedence. Monitor a running case with:

```bash
tail -f outputs/01_object_sphere_light_drop/console.log
python3 scripts/experiment.py status 01_object_sphere_light_drop
```
