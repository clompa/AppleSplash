#!/usr/bin/env bash
# Run every experiments/regression/*.json case into outputs/regression/LABEL/ and,
# unless LABEL is the reference itself, compare each case with the reference run.
#
#   ./scripts/run_regression.sh reference          # record the reference once
#   ./scripts/run_regression.sh step1a             # after a change: run + compare
#   ./scripts/run_regression.sh --no-build step1a  # skip the build
#   REFERENCE=other ./scripts/run_regression.sh x  # compare against another label
#   ./scripts/run_regression.sh --rtol 1e-9 x      # tolerance instead of bitwise
#
# Always record the reference and the checks with the SAME build folder (BUILD_DIR,
# default build/): compiler flags and OpenMP can change roundoff.
# Cases run in parallel (JOBS, default 4); each run itself is serial and deterministic.
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
build=true
compare_args=()
positional=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --no-build) build=false ;;
    --rtol|--atol) compare_args+=("$1" "$2"); shift ;;
    -*) echo "Unknown option: $1" >&2; exit 2 ;;
    *) positional+=("$1") ;;
  esac
  shift
done
if [[ ${#positional[@]} -ne 1 ]]; then
  echo "Usage: $0 [--no-build] [--rtol R] [--atol A] LABEL" >&2
  exit 2
fi
label="${positional[0]}"
reference="${REFERENCE:-reference}"
jobs="${JOBS:-4}"
cases_dir="$root/experiments/regression"
out="$root/outputs/regression/$label"

if [[ -e "$out" ]]; then
  echo "Refusing to overwrite existing regression run: $out" >&2
  exit 1
fi
if "$build"; then "$root/scripts/build.sh"; fi
binary="${BUILD_DIR:-$root/build}/dam_break"
if [[ ! -x "$binary" ]]; then
  echo "Simulator not found: $binary. Run scripts/build.sh first." >&2
  exit 1
fi
mkdir -p "$out"
git -C "$root" rev-parse HEAD > "$out/commit.txt"
git -C "$root" status --porcelain > "$out/uncommitted_changes.txt"
echo "${BUILD_DIR:-$root/build}" > "$out/build_dir.txt"

# Run all cases, at most $jobs at a time. A failed simulation is recorded, not fatal:
# the comparison below decides whether it matches the reference (which may also fail).
echo "Running $(ls "$cases_dir"/*.json | wc -l) cases into $out (JOBS=$jobs)"
start=$SECONDS
for config in "$cases_dir"/*.json; do
  name="$(basename "$config" .json)"
  while [[ $(jobs -rp | wc -l) -ge $jobs ]]; do wait -n || true; done
  ( "$binary" "$config" "$out/$name" > "$out/$name.console.log" 2>&1 \
      && echo "  done   $name" || echo "  FAILED $name (see $out/$name.console.log)" ) &
done
wait
echo "All cases finished in $((SECONDS - start)) s"

if [[ "$label" == "$reference" ]]; then
  echo "Recorded reference at $(cat "$out/commit.txt")"
  exit 0
fi
reference_dir="$root/outputs/regression/$reference"
if [[ ! -d "$reference_dir" ]]; then
  echo "No reference at $reference_dir; record it first: $0 $reference" >&2
  exit 1
fi

echo
echo "Comparing with $reference ($(cat "$reference_dir/commit.txt"))"
failed=()
for config in "$cases_dir"/*.json; do
  name="$(basename "$config" .json)"
  echo "$name"
  if [[ ! -f "$reference_dir/$name/summary.json" || ! -f "$out/$name/summary.json" ]]; then
    echo "  MISSING run (no summary.json in reference or new run)"
    failed+=("$name")
    continue
  fi
  python3 "$root/scripts/compare_runs.py" "${compare_args[@]}" "$reference_dir/$name" "$out/$name" \
    || failed+=("$name")
done
echo
if [[ ${#failed[@]} -eq 0 ]]; then
  echo "REGRESSION PASSED: all cases equal to $reference"
else
  echo "REGRESSION FAILED: ${failed[*]}"
  exit 1
fi
