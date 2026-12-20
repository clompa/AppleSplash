#!/usr/bin/env bash
# Long optimization check: one calibration impact, fixed one-frame transitions.
# Model and loss match gaot_current_v2; only the optimization budget is extended.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$here/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run_name="${1:-gaot_v2_long_fit_002}"
# The trainer stops cleanly at 10 h. The outer limit allows checkpoint cleanup
# and also bounds a hung job. There is no four-hour or plateau-based stop.
exec timeout --signal=INT --kill-after=60s 36600 \
  "$here/.venv/bin/python" -u "$here/train.py" \
  --config "$here/configs/gaot_long_fit_v2.json" \
  --mode trajectory --pair-policy fixed --debug-duration .5 \
  --debug-lead-steps 1 --run-name "$run_name" --steps 2000000 --max-seconds 36000
