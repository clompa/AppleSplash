# Complete 8 ms comparison suite

This suite complements `experiments/final_presentation_v2_4ms/`. Every new config
has an adaptive maximum timestep of **0.008 seconds**. CFL remains 0.4; the cap
is an upper bound, not a fixed step. Cases 01–09 explicitly restore the 8 ms cap
that was subsequently changed to 4 ms in the original v2 directory.

| Cases | Scene / question | Duration | Runs |
|---|---|---:|---:|
| 01–03 | Hydrostatic: divergence ON/OFF, XSPH OFF | 5 s | 3 |
| 04–05 | Water dam: divergence ON/OFF | 8 s | 2 |
| 06–07 | Sphere drop: density 900/1,200 kg/m³ | 8 s | 2 |
| 08–09 | Apple splash: divergence ON/OFF | 8 s | 2 |
| 10–11 | Long apple dam: divergence ON/OFF | 8 s | 2 |
| 14 | Long apple dam: no warm start | 8 s | 1 |
| 15 | Long apple dam: density warm start only | 8 s | 1 |
| 16 | Long apple dam: full divergence warm start | 8 s | 1 |
| 17 | Long apple dam: serial build, OpenMP 4 / 8 threads | 2 s | 3 |

There are **15 JSON configs, 17 new simulations and 15 Slurm jobs**. The three
OpenMP runs execute sequentially on the same allocated node. The normal 14 runs
each have their own job and use eight OpenMP threads.

The original v2 cases 12/13 are deliberately **4 ms references**. Reuse the
separate batch's `fp2_4ms_10_apple_dam_div_on` and
`fp2_4ms_11_apple_dam_div_off`, which have those exact numerical settings; no
additional 4 ms simulations are submitted here.

Physics defaults remain density/divergence warm-start weights [1.0, 0.5], XSPH
0.05 (except 03), density tolerance 1e-4, divergence tolerance 1e-3 and relaxation
0.5. Case 14 disables both warm guesses; 15 uses [1, 0]; 16 uses [1, 1]. All other
settings match their corresponding original v2 config.

The OpenMP executable is copied from the tested 4 ms batch. Before reuse, the
preflight verifies its hash and the source hashes of all compiled project inputs,
then runs a startup for every config and a 0.2 s long apple dam. This preserves the
same solver binary across 4/8 ms physics comparisons. The benchmark job builds a
true serial executable, runs focused equation/operator tests plus its own smoke
check, then measures the three thread/build variants. Frame output is off in all
three performance runs; compilation and archiving are outside step timing.

## Euler locations and storage

- Repository: `/cluster/home/clompa/apple_splash`
- Batch, frozen inputs, scheduler logs: `/cluster/home/clompa/apple_splash/batches/fp2_8ms_20261214`
- Raw results: `/cluster/scratch/clompa/apple_splash/fp2_8ms_20261214`
- Complete compressed runs: `/cluster/scratch/clompa/apple_splash/fp2_8ms_20261214_archives`

Both raw results and compressed archives use scratch for this batch. This avoids
filling the home quota alongside the existing 4 ms home archives. Scratch files
are purged after 15 days; retrieve the 8 ms archives before then. The original
4 ms batch's storage policy remains unchanged.

See `scripts/hpc/README.md` for preflight and submission commands. Each new run
has its own console log, resolved config, frozen executable/source/assets and
recording. Existing outputs are never overwritten.
