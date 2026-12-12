#!/usr/bin/env bash
set -euo pipefail
# Bound the default team size; honor explicit caller/HPC thread settings.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" OMP_DYNAMIC="${OMP_DYNAMIC:-FALSE}"
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
build=true
plot=false
positional=()
# Collect options separately so --plot and --no-build work in either order.
while [[ $# -gt 0 ]]; do
  case "$1" in
    --no-build) build=false ;;
    --plot) plot=true ;;
    --) shift; positional+=("$@"); break ;;
    -*) echo "Unknown option: $1" >&2; exit 2 ;;
    *) positional+=("$1") ;;
  esac
  shift
done
set -- "${positional[@]}"
if [[ $# -gt 2 ]]; then
  echo "Usage: $0 [--no-build] [--plot] [CONFIG.json] [NEW_OUTPUT_DIRECTORY]" >&2
  exit 2
fi
config="${1:-$root/experiments/reference_cases/dam_break.json}"
run="${2:-$root/outputs/dam_break_$(date -u +%Y%m%dT%H%M%S)_$$}"
# Check the same directory whether or not the caller includes a trailing slash.
while [[ "$run" != / && "$run" == */ ]]; do run="${run%/}"; done
if [[ -e "$run" || -L "$run" ]]; then
  echo "Refusing to overwrite existing run: $run" >&2
  exit 1
fi
if "$build"; then "$root/scripts/build.sh"; fi
binary="${BUILD_DIR:-$root/build}/dam_break"
if [[ ! -x "$binary" ]]; then
  echo "Simulator not found: $binary. Run scripts/build.sh first." >&2
  exit 1
fi
status=0
"$binary" "$config" "$run" || status=$?
# Keep provenance for initialized runs, including numerical failures, but never
# manufacture a run directory after configuration/recorder initialization fails.
if [[ -f "$run/summary.json" ]]; then
  python3 "$root/scripts/provenance.py" "$run" "${BUILD_DIR:-$root/build}"
fi
# Plot only completed runs. A simulation failure keeps its original exit status;
# successful plots belong to this run's plots/ directory, using the existing tool.
if "$plot" && [[ "$status" -eq 0 ]]; then
  "$root/scripts/plot_experiment.sh" --no-build "$run"
fi
exit "$status"
