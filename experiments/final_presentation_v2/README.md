# Final-presentation experiments, v2

These configs replace `../final_presentation/`. That directory stays as provenance for
the first batch. This suite is qualitative: one run per variant, with no repetitions
or statistics. Each run supports a specific claim from the DFSPH paper, or one of our
own findings.

Changes from v1:
- **Warm start:** every config sets `density_warm_start_scale: 1.0` and
  `divergence_warm_start_scale: 0.5`. The v1 configs omitted both keys, so every v1
  ON run used the full divergence guess, which causes interior expansion during
  impacts.
- **Time-step cap:** 8 ms instead of 4 ms. The 4 ms cap is kept only as the
  comparison pair 12/13.
- **Duration:** scenes that ran 12 s now run 8 s. The last seconds were only
  relaxation.
- **Complex dam:** the long apple dam replaces the long sphere dam. 09 and 14 in v1
  used the same scene and differed only in object, duration and cap.
- **Removed:** the 100 ms cap, the coarse hydrostatic warm-start runs and the water
  OpenMP run. Warm start and OpenMP are now measured on the complex dam.

All distances are in metres, y points up, and water rest density is 1,000 kg/m³.
Shared settings:
- Adaptive time step with CFL 0.4.
- XSPH 0.05 (except 03).
- Density tolerance 1e-4 and divergence tolerance 1e-3, the paper's 0.01 % and 0.1 %.
- Relaxation 0.5.
- At least 2 density iterations and 1 divergence iteration.

## Inventory

| Config | Scene | Variant | Duration | Cap | Shows |
|---|---|---|---:|---:|---|
| `fp2_01_hydro_div_on` | Hydrostatic, 5,120 particles, 0.1 m spacing | ON | 5 s | 8 ms | Baseline |
| `fp2_02_hydro_div_off` | Hydrostatic | OFF | 5 s | 8 ms | Divergence, robustness; analogue of paper Fig. 4 |
| `fp2_03_hydro_xsph_off` | Hydrostatic | ON, XSPH 0 | 5 s | 8 ms | Without viscosity the water keeps moving |
| `fp2_04_water_dam_div_on` / `05_…_off` | Water dam, 13,824 particles | ON / OFF | 8 s | 8 ms | The paper's canonical scene, fluid only |
| `fp2_06_sphere_light` / `07_sphere_heavy` | Sphere drop, 900 / 1,200 kg/m³ | ON | 8 s | 8 ms | Float vs sink (coupling) |
| `fp2_08_apple_splash_div_on` / `09_…_off` | Apple drop, 900 kg/m³ | ON / OFF | 8 s | 8 ms | Showcase; impact on still water |
| `fp2_10_apple_dam_div_on` / `11_…_off` | Complex dam: apple on the floor, 17,280 particles | ON / OFF | 8 s | 8 ms | Hardest scene; baseline for the performance runs |
| `fp2_12_apple_dam_4ms_div_on` / `13_…_off` | Complex dam | ON / OFF | 8 s | 4 ms | Paper's step; steps and wall time vs 10/11 |
| `fp2_14_apple_dam_warm_off` | Complex dam | `warm_start: false` | 8 s | 8 ms | Density warm start is essential |
| `fp2_15_apple_dam_warm_density_only` | Complex dam | Weights [1, 0] | 8 s | 8 ms | Divergence warm start is not needed for iterations |
| `fp2_16_apple_dam_warm_full` | Complex dam | Weights [1, 1], as in the paper | 8 s | 8 ms | Interior expansion; why we use 0.5 |
| `fp2_17_apple_dam_openmp` | Complex dam, frames off | ON | 2 s | 8 ms | Serial build vs OpenMP with 4 and 8 threads |

Within each pair, the configs differ only in the listed variant; check with a JSON diff.

## What the paper claims

Source: Bender & Koschier, SCA 2015, and the TVCG 2017 extension.

| Point | In the paper? | Notes |
|---|---|---|
| Better incompressibility | Partly | The density solver holds the average density error below 0.01 % in every run. The divergence solver adds "incompressibility on velocity level", shown with the divergence error (Fig. 2). The paper never claims the divergence solver lowers the density error, so equal density errors ON and OFF are expected. |
| Robustness | Yes | Fig. 4: a resting pillar jumps without divergence correction (5 ms cap). Fig. 5: a falling cube shows artifacts with the divergence solver off. Fig. 6: Bullet rigid bodies. |
| Fewer solver iterations | Yes | Because the density error stays small, the *density* solver needs fewer iterations. Report density iterations and the total. |
| Larger steps, fewer steps | Indirectly | Stability allows larger steps, so the neighbour search runs less often. There is no ON vs OFF step-count comparison; "fewer steps at 8 ms" is our result. |
| Warm start | For both solvers | Full warm start for both solvers, about 3× fewer iterations. **"Not needed for divergence" is our finding.** It deviates from the paper. SPlisHSPlasH uses about half. |

There is no surface tension here; the paper uses Akinci 2013. Surface underdensity
with divergence ON is therefore expected.

## Expectations from earlier runs

These come from the long apple dam at a 4 ms cap, first 8 s, on Euler:
- **Steps:** with a 4 ms cap the step sits at the cap about 70 % of the time, and ON
  and OFF need the same number of steps (2,858 vs 2,833). A difference in steps can
  only appear with the 8 ms cap.
- **Divergence solver:** it always stops at its 1-iteration minimum. Its residual
  starts at about 0.2× tolerance (median) and stays below tolerance at the 99th
  percentile, even without a warm start. The paper reports 1.0–2.8 iterations for 1–4 ms.
- **Density solver:** about 19 iterations ON vs 21 OFF, and 81 without a warm start.
- **Interior impact density error:** with weights [1, 1] it was 0.86 %, with
  [1, 0.5] 0.25 %, and with OFF 0.18 %.

## Running

From the repository root:

```bash
./scripts/build.sh                      # OpenMP on (default)
python3 scripts/experiment.py list | grep fp2_
OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE python3 scripts/experiment.py run fp2_10_apple_dam_div_on --no-build
```

For comparable wall times:
- Run 10–17 on the same CPU model with the same core count.
- Compare the sum of `step_wall_seconds` from `records/diagnostics.csv`. It excludes
  frame I/O.

Iteration and step counts do not depend on the machine.

For 17, run three cases one after another on one node, each with a fresh run ID:
1. A build with `APPLE_ENABLE_OPENMP=OFF`.
2. The OpenMP build with `OMP_NUM_THREADS=4`.
3. The OpenMP build with `OMP_NUM_THREADS=8`.

## Aggregation

Report one row per run from `records/diagnostics.csv`:

| Group | Columns |
|---|---|
| Density | Time-weighted `density_error_rms`, `bulk_density_error_rms` and `density_signed_error_mean`; peak `compression_max` |
| Divergence | Time-weighted `divergence_rms` and `bulk_divergence_rms` |
| Iterations | Mean `density_iterations` and `divergence_iterations` per step, and their total |
| Time | Steps, mean `dt`, sum of `step_wall_seconds` |
| Robustness | Non-converged steps, maximum iterations, peak `speed_max`, late kinetic energy |

Weight the time averages by `dt`. ON and OFF take different numbers of steps, and a
per-step mean over-weights the small-step impact phase. For the dams, also split
impact (0–1.5 s) from the rest.
