#!/usr/bin/env bash
set -euo pipefail
# Bound the default team size; honor explicit caller/HPC thread settings.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" OMP_DYNAMIC="${OMP_DYNAMIC:-FALSE}"
build=true
if [[ "${1:-}" == "--no-build" ]]; then build=false; shift; fi
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export BUILD_DIR="${BUILD_DIR:-$root/build-viewer}"
if "$build"; then "$root/scripts/build.sh" -DAPPLE_BUILD_VIEWER=ON; fi
if [[ ! -x "$BUILD_DIR/dam_viewer" ]]; then
  echo "Viewer not found. Build with APPLE_BUILD_VIEWER=ON first." >&2
  exit 1
fi
exec "$BUILD_DIR/dam_viewer" --live "${1:-$root/experiments/reference_cases/dam_break.json}"
