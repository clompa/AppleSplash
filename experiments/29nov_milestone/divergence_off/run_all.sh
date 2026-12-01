#!/usr/bin/env bash
# Launch the four divergence-off copies through the original batch runner.
# All other settings match the recorded 03–06 cases; plotting is enabled there.
set -euo pipefail
folder="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
export MILESTONE_CONFIG_DIR="$folder"
export MILESTONE_JOBS="${MILESTONE_JOBS:-4}"
exec bash "$folder/../run_all.sh"
