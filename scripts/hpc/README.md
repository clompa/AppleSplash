# Euler physics batch

These scripts run the eleven configs in `experiments/final_presentation_v2_4ms/`.
They do not change the solver or the existing performance experiments.

## Environment and dependencies

The shared environment loads `stack/2024-06`, `gcc/12.2.0`, `cmake/3.27.7` and
`eigen/3.4.0`. OpenMP is explicitly enabled. Jobs request one task, eight CPUs,
2,048 MB per CPU, partition `normal.4h` and CPU feature `EPYC_7H12`. They use the
account's configured default allocation.

Prepare a checkout at `/cluster/home/clompa/apple_splash`. When GitHub credentials
are unavailable on Euler, create a Git bundle locally and clone that bundle on
Euler; no private key or token needs to be copied. Keep the GitHub origin URL for
future authenticated access. Local rendering changes are unnecessary.

Stage these build inputs on the login node:

- Bullet 3.24 source in `deps/bullet3`, tag commit
  `7dee3436e747958e7088dfdcea0e4ae031ce619e`. Sparse checkout of `src` and `build3`
  is sufficient when all Bullet demos and extras are disabled by our CMake file.
- nlohmann/json 3.11.3 single header in `deps/json/nlohmann/json.hpp`, SHA-256
  `9bea4c8066ef4a1c206b2be5a36302f8926f7fdc6087af5d20b417d0cf103ea6`.

Use `.git/info/exclude` for machine-local `/deps/` and `/batches/`. No Python
packages beyond the standard library are needed for running the simulator or
these launchers. Build and physics execute on compute nodes, not the login node.

## Build, then smoke test

From the Euler checkout:

```bash
batch=/cluster/home/clompa/apple_splash/batches/fp2_4ms_20261214
mkdir -p "$batch/slurm"
sbatch --output="$batch/slurm/build-%j.log" \
  scripts/hpc/euler_build_smoke.sbatch \
  /cluster/home/clompa/apple_splash \
  /cluster/home/clompa/apple_splash/build-euler-4ms "$batch"
```

The job builds Bullet in double precision, builds the headless OpenMP simulator,
and runs CTest. Then `smoke_physics.py` runs one startup step for every config,
and 0.2 simulated seconds of the long apple dam with divergence ON. Only smoke
copies have their durations shortened and frame output disabled.

A successful job creates `smoke_passed.json` plus a frozen executable, CMake
cache and eleven config copies inside the batch directory. The receipt includes
hashes and the smoke summaries. A failed test leaves its logs and creates no
success receipt. Use a fresh batch folder for a new independent batch.

## Submit the full physics jobs

Only after the build/smoke job completes successfully:

```bash
python3 scripts/hpc/submit_euler_physics.py \
  /cluster/home/clompa/apple_splash/batches/fp2_4ms_20261214 \
  /cluster/scratch/clompa/apple_splash/fp2_4ms_20261214
```

The submitter refuses a missing success receipt, changed executable, existing
run folders, or an already submitted batch. It submits one job per experiment,
recording each accepted ID immediately in `jobs.json`. Partial submission does
not silently resubmit already accepted jobs. Each job verifies its config hash
and uses the exact executable that passed the smoke test.

Raw results live under the scratch output root, one folder per experiment,
including `console.log`, `records/` and provenance. Slurm logs are indexed in the
batch's `slurm/` folder and copied into each result folder on completion. Hardware,
module and allocation information are retained separately from measured physics.

After a successful simulation, the job saves a complete compressed run in
`batches/fp2_4ms_20261214/archives/<experiment_id>.tar.gz`, with a checksum. This
preserves frames in home storage while the larger raw copies remain on temporary
scratch. Physics timing uses the sum of `step_wall_seconds`, excluding recording
I/O and archiving. A home-quota/archive error fails the job but preserves the raw
simulation output for recovery.

## Monitor

```bash
squeue -u "$USER"
cat /cluster/home/clompa/apple_splash/batches/fp2_4ms_20261214/jobs.json
sacct -j JOB_ID --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS
```

Do not alter a running batch's frozen executable/configs. A later change belongs
in a new config, batch and output folder.
