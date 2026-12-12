#!/usr/bin/env bash
set -euo pipefail
# Bound the default team size; honor explicit caller/HPC thread settings.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" OMP_DYNAMIC="${OMP_DYNAMIC:-FALSE}"
build=true
if [[ "${1:-}" == "--no-build" ]]; then build=false; shift; fi
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ $# -ne 1 ]]; then echo "Usage: $0 [--no-build] RUN_DIRECTORY" >&2; exit 2; fi
export BUILD_DIR="${BUILD_DIR:-$root/build-viewer}"
if "$build"; then "$root/scripts/build.sh" -DAPPLE_BUILD_VIEWER=ON; fi
if [[ ! -x "$BUILD_DIR/dam_viewer" ]]; then
  echo "Viewer not found. Build with APPLE_BUILD_VIEWER=ON first." >&2
  exit 1
fi
exec "${BUILD_DIR:-$root/build}/dam_viewer" --replay "$1"
