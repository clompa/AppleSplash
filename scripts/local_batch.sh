#!/usr/bin/env bash
# Run local experiments sequentially, building once and keeping each run isolated.
# Edit experiments below, or pass explicit config paths after the options.
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" OMP_DYNAMIC="${OMP_DYNAMIC:-FALSE}"

# Paths in this editable list are relative to the repository, not the shell's cwd.
# Each config NAME.json produces outputs/NAME/ through the managed launcher.
experiments=(
  "experiments/3d/object_baseline/02_object_sphere_heavy_drop.json"
  "experiments/3d/object_baseline/03_object_apple_drop.json"
  "experiments/3d/object_baseline/04_object_apple_dam.json"
  "experiments/3d/object_baseline/05_object_dam_water.json"
)

usage() {
  echo "Usage: $0 [--no-build] [--plot] [CONFIG.json ...]"
  echo "Without config arguments, run the editable experiments list in this script."
  echo "Relative config paths are resolved from $root."
  echo "Existing outputs are refused; the batch stops at the first failed run or plot."
}

# Collect flags independently so they can appear before or after config paths.
build=true
plot=false
requested=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --no-build) build=false ;;
    --plot) plot=true ;;
    --help|-h) usage; exit 0 ;;
    --) shift; requested+=("$@"); break ;;
    -*) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    *) requested+=("$1") ;;
  esac
  shift
done
if [[ ${#requested[@]} -gt 0 ]]; then experiments=("${requested[@]}"); fi
if [[ ${#experiments[@]} -eq 0 ]]; then
  echo "No experiments selected." >&2
  exit 2
fi

# Validate the entire queue before spending time building or running its first case.
# Duplicate stems would target the same output folder, even in different directories.
configs=()
ids=()
declare -A seen=()
for config in "${experiments[@]}"; do
  if [[ "$config" != /* ]]; then config="$root/$config"; fi
  if [[ ! -f "$config" || "$config" != *.json ]]; then
    echo "Expected an existing JSON config: $config" >&2
    exit 2
  fi
  id="$(basename -- "$config" .json)"
  if [[ ! "$id" =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]]; then
    echo "Invalid experiment name: $id" >&2
    exit 2
  fi
  if [[ -n "${seen[$id]:-}" ]]; then
    echo "Duplicate experiment name: $id" >&2
    exit 2
  fi
  run="$root/outputs/$id"
  if [[ -e "$run" || -L "$run" ]]; then
    echo "Refusing to overwrite existing run: $run" >&2
    exit 1
  fi
  seen[$id]=1
  configs+=("$config")
  ids+=("$id")
done

# Build only once. Each managed run still freezes its own executable and source.
build_dir="${BUILD_DIR:-$root/build}"
if [[ "$build_dir" != /* ]]; then build_dir="$PWD/$build_dir"; fi
if "$build"; then "$root/scripts/build.sh"; fi
if [[ ! -x "$build_dir/dam_break" ]]; then
  echo "Simulator not found: $build_dir/dam_break. Run scripts/build.sh first." >&2
  exit 1
fi

# The launcher owns directory creation and captures simulator stdout/stderr in
# console.log. Wait for each run, then optionally append plot output to that log.
for index in "${!configs[@]}"; do
  id="${ids[$index]}"
  run="$root/outputs/$id"
  echo "[$((index + 1))/${#configs[@]}] Running $id"
  echo "Simulation log: $run/console.log"
  if python3 "$root/scripts/experiment.py" run "$id" --config "${configs[$index]}" \
      --build-dir "$build_dir" --no-build; then
    if "$plot"; then
      "$root/scripts/plot_experiment.sh" --no-build "$run/records" --out "$run/plots" \
        2>&1 | tee -a "$run/console.log"
    fi
  else
    status=$?
    echo "Failed: $id (exit $status). Inspect $run/console.log and $run/status.json." >&2
    exit "$status"
  fi
  echo "Completed: $run"
done
