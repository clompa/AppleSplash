# Final-presentation experiments

These seventeen configs cover water controls, dynamic objects and short performance
comparisons. They are inputs for reproducible runs, not a claim that every variant
has completed or that all results use the latest warm-start setting.

All distances are metres, y points upward, and water rest density is 1,000 kg/m³.
The hydrostatic and warm-start cases use 0.1 m fluid spacing. The dam-break and
object cases use 0.01 m spacing. Kernel support is twice the fluid spacing.

## Config inventory

| Prefix | Experiment | Duration | Initial particles | Maximum timestep |
|---|---|---:|---:|---:|
| 01 / 02 | Hydrostatic, divergence ON / OFF | 5 s | 5,120 | 4 ms |
| 03 | Hydrostatic, XSPH OFF, divergence ON | 5 s | 5,120 | 4 ms |
| 04 / 05 | Compact water dam, divergence ON / OFF | 12 s | 13,824 | 4 ms |
| 06 / 07 | Light / heavy sphere, density 900 / 1,200 kg/m³ | 12 s | 9,216 | 4 ms |
| 08 | Apple drop | 12 s | 9,216 | 4 ms |
| 09 / 10 | Long apple dam, divergence ON / OFF | 12 s | 17,280 | 4 ms |
| 11 / 12 | Warm start ON / OFF | 2 s | 5,120 | Fixed 4 ms |
| 13 | Water workload for 1 / 2 / 4 OpenMP threads | 1 s | 13,824 | 4 ms |
| 14 / 15 | Long sphere dam, divergence ON / OFF | 6 s | 17,280 | 8 ms |
| 16 / 17 | Long sphere dam, divergence ON / OFF | 6 s | 17,280 | 100 ms |

Except for 11/12, timesteps are adaptive with CFL 0.4. An 8 ms or 100 ms cap
**does not prescribe that timestep**: velocities can require much smaller steps.
The ON/OFF pairs differ only in `solver.divergence_correction`. The sphere-drop
pair differs only in object density; the warm-start pair only in `warm_start`.

Shared controls are XSPH epsilon 0.05 (except 03), density tolerance 0.0001,
divergence tolerance 0.001, relaxation 0.5, at most 2,000 projection iterations,
and minimum iteration counts 2 for density and 1 for divergence. Boundary spacing
matches fluid spacing, with inward offset 0.6 times that spacing.

The long dam tank is 0.80 × 0.42 × 0.24 m, with a 0.30 × 0.24 × 0.24 m water
block. The object begins dry on the floor at x=0.48 m, z=0.12 m. Apple COM height
is 0.0397104950620582 m; sphere COM height is 0.0501 m. Their lowest physical
point plus the explicit 0.0001 m Bullet hull margin touches the bottom. Long-dam
particle removal extends to x=1.05 m so nearby splashes remain active.

## Warm-start provenance

Commit `d8a803a` introduced independent `density_warm_start_scale` and
`divergence_warm_start_scale` controls. Both default to 1.0 for compatibility.
These configs omit those fields, preserving the original full-strength guesses.
In 12, `warm_start: false` disables both guesses.

Consequently, rerunning these configs on the updated solver does **not**
automatically select a reduced divergence warm start. To compare the reported
improvement from a 0.5 divergence guess, make an explicit new config with
`density_warm_start_scale: 1.0` and `divergence_warm_start_scale: 0.5`, and use a new
run ID. Keep its ON/OFF controls matched. Preserve the original configs and record
the resolved settings and executable hash when comparing old and new results.

## Run from any checkout

From the repository root:

```bash
./scripts/build.sh
python3 scripts/experiment.py list
python3 scripts/experiment.py run 09_fp_apple_dam_long_on --no-build
```

The build script enables OpenMP by default. Set `OMP_NUM_THREADS` explicitly for
comparisons. `run` waits for completion; use `start` instead to detach. Every run
owns `outputs/<run_id>/`, including `console.log`, `status.json`, the frozen
executable/input, source provenance, and `records/`. Existing run directories
are never overwritten.

For another run of the same config, use a fresh ID and an explicit config path:

```bash
OMP_NUM_THREADS=4 OMP_DYNAMIC=FALSE python3 scripts/experiment.py run apple_long_repeat \
  --config experiments/final_presentation/09_fp_apple_dam_long_on.json --no-build
python3 scripts/experiment.py status apple_long_repeat
python3 scripts/experiment.py plot apple_long_repeat
```

The sphere and apple bundles under `assets/runtime/` are already tracked. Config
asset paths are relative to each JSON file, so a fresh checkout needs no sampling
cache or regenerated meshes. The managed launcher resolves those paths before
freezing the input and the recorder copies verified assets into the recording.

For warm-start and OpenMP measurements, run three sequential repetitions with
fresh IDs. For 13 use 1, 2 and 4 threads with `OMP_DYNAMIC=FALSE`. Frame output is
disabled in 11–13 to keep the performance workloads comparable. Compare both
physics-step time and recording-inclusive wall time; compilation is excluded.

## Existing local results and interpretation

The first batch, `outputs/fp_batch_20261213/`, completed 22 new jobs. It reused
three earlier recordings: `05_object_dam_water` for 04,
`02_object_sphere_heavy_drop` for 07, and `03_object_apple_drop` for 08. Those runs
used executable SHA-256
`1550d5d4981053206c113aa65d18808d14c8d15304e249bfb30d98e64d909eeb`.
This is historical provenance, not the hash of a newly rebuilt solver.

Recordings and local presentation tools are not included in this config commit.
Another agent can run the suite through `scripts/experiment.py` without the local
slide builder, snapshot tooling or rendering changes.

Compare matching physical times, not frame indices. Hydrostatic presentation
plots previously stopped at 4.9 s to avoid the tiny final-step artifact; raw
recordings retain the endpoint. Density RMS includes compression and underdensity.
The CSV's density-based bulk threshold is a support heuristic, not an exact
interior classifier. Report populations, analysis intervals and warm-start scales
when comparing results. Earlier full-strength divergence warm-start results
should not be used to characterize a reduced-guess implementation without reruns.
