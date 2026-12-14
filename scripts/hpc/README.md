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

## Complete 8 ms suite

The new configs live in `experiments/final_presentation_v2_8ms/`. There are eleven
physics cases, three warm-start ablations and one config for the three OpenMP
variants. The existing 4 ms long-dam pair supplies the timestep references.

Prepare a fresh batch, reusing the exact tested OpenMP executable:

```bash
batch=/cluster/home/clompa/apple_splash/batches/fp2_8ms_20261214
mkdir -p "$batch/slurm"
sbatch --output="$batch/slurm/prepare-%j.log" \
  scripts/hpc/euler_prepare_suite.sbatch \
  /cluster/home/clompa/apple_splash \
  /cluster/home/clompa/apple_splash/batches/fp2_4ms_20261214/build "$batch" \
  /cluster/scratch/clompa/apple_splash/fp2_4ms_20261214/fp2_4ms_01_hydro_div_on/provenance.json
```

This checks the reused executable and compiled-source hashes, all fifteen
startups, and a 0.2 s apple-dam run. After success:

```bash
python3 scripts/hpc/submit_euler_physics.py \
  /cluster/home/clompa/apple_splash/batches/fp2_8ms_20261214 \
  /cluster/scratch/clompa/apple_splash/fp2_8ms_20261214 \
  --archive-root /cluster/scratch/clompa/apple_splash/fp2_8ms_20261214_archives \
  --openmp-benchmark fp2_8ms_17_apple_dam_openmp
```

This submits fourteen independent physics/ablation jobs and one OpenMP benchmark
job, giving seventeen recorded simulations. The benchmark builds and checks a
true serial binary before sequentially running serial, four-thread and eight-thread
variants on the same node. No frames are saved in the benchmark; every variant
retains its own diagnostics, executable and provenance. Build time is excluded.

The general smoke checker accepts `--suite`, `--count` and `--impact-prefix`;
its defaults preserve the original eleven-case 4 ms workflow. The normal job
accepts an optional archive destination. Existing 4 ms submissions still archive
in home. The 8 ms batch explicitly places raw results **and** compressed archives
on scratch because home headroom is limited. Retrieve those archives before the
15-day scratch expiry; small batch logs, proofs and configs remain in home.
# Isolated simulation-to-video smoke test

`euler_render_smoke.sbatch` builds and runs CTest, then runs a 0.4-second copy of
the warm-v2 apple pilot, reconstructs saved water states, renders the textured
apple/glass tank, and encodes 12 frames at 30 FPS (960×540, 64 Cycles samples).
It checks the PNG sizes and the encoded video's frame count, duration and size.
The original 1.2-second experiment is unchanged. `smoke.json` records stage times
and final acceptance results; `movie/render/status.json` reports image progress.

Prepare a detached worktree pinned to a reviewed commit, an isolated locked Python
environment with the rendering and mesh-sampling extras, and Blender 4.5.17 before
submission. No downloads occur on compute nodes. Use a new batch directory and a
nonexistent build directory for every attempt. Pass these absolute arguments:

```text
sbatch --output=BATCH/slurm-%j.log scripts/hpc/euler_render_smoke.sbatch \
  WORKTREE NEW_BUILD BATCH PYTHON BLENDER EXISTING_DEPENDENCY_CHECKOUT
```

The last argument supplies only `deps/bullet3` and `deps/json` read-only. It does
not rebuild, switch branches, change environments, or write outputs in that
checkout. One task requests eight CPUs, 16 GiB total and one hour; stages execute
sequentially within that allocation. Simulation provenance and copied assets are
kept under `BATCH/simulation/smoke/`; movie artifacts are under `BATCH/movie/`.
Scratch is suitable for these large temporary artifacts. Copy the completed MP4,
preview PNGs and receipts to home/local storage after acceptance.
