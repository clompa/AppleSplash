# Physics references with a 4 ms timestep cap

These eleven configs copy cases 01–11 from `experiments/final_presentation_v2/`
at source commit `a2dca2e`. **Only `time.max_dt` changes, from 0.008 to 0.004
seconds.** Commit `7843715`, merged while preparing this batch, independently
changed original v2 cases 01–09 to 4 ms too. This dedicated suite retains a
consistent set of IDs for the complete 01–11 physics batch; existing 8 ms
performance comparisons remain available.

All cases retain adaptive CFL 0.4, density/divergence warm-start weights
[1.0, 0.5], XSPH epsilon 0.05 except case 03, density tolerance 1e-4 and divergence
tolerance 1e-3. A cap is an upper bound; impact timesteps may be smaller.

| Cases | Scene | Variants | Duration | Initial particles |
|---|---|---|---:|---:|
| 01–03 | Hydrostatic | Divergence ON/OFF, XSPH OFF | 5 s | 5,120 |
| 04–05 | Water dam | Divergence ON/OFF | 8 s | 13,824 |
| 06–07 | Sphere drop | Density 900/1,200 kg/m³ | 8 s | 9,216 |
| 08–09 | Apple splash | Divergence ON/OFF | 8 s | 9,216 |
| 10–11 | Long apple dam | Divergence ON/OFF | 8 s | 17,280 |

Cases 10/11 match the existing v2 12/13 physics settings. They are included here
so the complete new physics batch has consistent IDs and execution provenance.
Imported assets use the already tracked `assets/runtime/` bundles.

From the repository root:

```bash
./scripts/build.sh
OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE python3 scripts/experiment.py run fp2_4ms_10_apple_dam_div_on --no-build
```

Each result owns `outputs/<experiment_id>/` with frozen input, executable, source,
asset copies and logs. Existing runs are never overwritten. Compare matching
physical times and retain the separate compression, underdensity and divergence
measurements; successful solver stopping is not a bound on measured density RMS.

Euler setup and submission are documented in `scripts/hpc/README.md`. Physics
jobs use one node, eight OpenMP threads and the same EPYC_7H12 CPU model. Build
and smoke checks must pass before full jobs can be submitted.
