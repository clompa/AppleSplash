#!/usr/bin/env bash
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ $# -ne 1 ]]; then echo "Usage: $0 RUN_DIRECTORY" >&2; exit 2; fi
export BUILD_DIR="${BUILD_DIR:-$root/build-viewer}"
"$root/scripts/build.sh" -DAPPLE_BUILD_VIEWER=ON
exec "${BUILD_DIR:-$root/build}/dam_viewer" --replay "$1"
