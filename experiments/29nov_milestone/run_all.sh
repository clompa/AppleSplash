#!/usr/bin/env bash
# Run six milestone experiments in batches of at most four single-threaded jobs.
# From any directory: bash /path/to/AppleSplash/experiments/29nov_milestone/run_all.sh
# Optional: MILESTONE_JOBS=2 MILESTONE_PREFIX=29nov_repeat bash experiments/29nov_milestone/run_all.sh
set -euo pipefail
folder="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
root="$(cd -- "$folder/../.." && pwd)"
parallel="${MILESTONE_JOBS:-4}"
prefix="${MILESTONE_PREFIX:-29nov}"
# An alternate directory reuses this launcher for matched comparison batches.
config_folder="${MILESTONE_CONFIG_DIR:-$folder}"
shopt -s nullglob
configs=("$config_folder"/*.json)
if (( ${#configs[@]} == 0 )); then
  echo "No JSON configurations in $config_folder" >&2
  exit 2
fi

# Reuse the existing build and plotting tools. These jobs never compile C++.
if [[ ! "$parallel" =~ ^[1-4]$ || ! "$prefix" =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]]; then
  echo "Use MILESTONE_JOBS=1..4 and an alphanumeric MILESTONE_PREFIX (underscores/hyphens allowed)." >&2
  exit 2
fi
if [[ ! -x "${BUILD_DIR:-$root/build}/dam_break" ]]; then
  echo "Build the simulator once with scripts/build.sh before launching this batch." >&2
  exit 1
fi
if [[ ! -x "$root/.venv/bin/python" ]]; then
  echo "Install plotting dependencies with uv sync --locked first." >&2
  exit 1
fi
cd -- "$root"

# Reject existing IDs before starting any work. Each experiment owns its complete
# output folder; a new prefix lets you repeat the batch without replacing results.
for config in "${configs[@]}"; do
  name="$(basename -- "$config" .json)"
  run="$root/outputs/${prefix}_${name}"
  if [[ -e "$run" || -L "$run" ]]; then
    echo "Output already exists: $run. Choose a new MILESTONE_PREFIX." >&2
    exit 1
  fi
done

# Limit any numerical-library threads used by plotting as well as the simulator.
# CPU affinity is left to the OS; at most four experiments run simultaneously.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
pids=()
failed=0

# Delegate snapshots, executable capture and status ownership to the managed
# launcher. Plot only after a successful run, keeping derived files in analysis/.
run_case() {
  local config="$1" name="$2"
  echo "Starting $name"
  python3 "$root/scripts/experiment.py" run "$name" --config "$config" \
    --build-dir "${BUILD_DIR:-$root/build}" --no-build || return "$?"
  "$root/.venv/bin/python" "$root/scripts/plot.py" "$root/outputs/$name/records" \
    --out "$root/outputs/$name/analysis" > "$root/outputs/$name/analysis.log" 2>&1 || return "$?"
  echo "Completed $name"
}

# Waiting for a whole batch keeps scheduling simple. Failed jobs do not cancel
# the other experiments; the script reports failure after waiting for all six.
wait_for_batch() {
  local job_pid
  for job_pid in "${pids[@]}"; do
    if ! wait "$job_pid"; then failed=1; fi
  done
  pids=()
}
for config in "${configs[@]}"; do
  name="$(basename -- "$config" .json)"
  run_case "$config" "${prefix}_${name}" &
  pids+=("$!")
  if (( ${#pids[@]} == parallel )); then wait_for_batch; fi
done
wait_for_batch
exit "$failed"
