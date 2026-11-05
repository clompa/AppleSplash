#!/usr/bin/env bash
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export BUILD_DIR="${BUILD_DIR:-$root/build-viewer}"
"$root/scripts/build.sh" -DAPPLE_BUILD_VIEWER=ON
exec "$BUILD_DIR/dam_viewer" --live "${1:-$root/configs/dam_break.json}"
