#!/usr/bin/env bash
# Fresh full-data run. No calibration checkpoint or calibration normalization.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$here/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
run_name="${1:-gaot_v2_full_long_001}"
exec timeout --signal=INT --kill-after=60s 36600 \
  "$here/.venv/bin/python" -u "$here/train.py" \
  --config "$here/configs/gaot_full_long_v2.json" \
  --mode train --run-name "$run_name" --steps 400000 --max-seconds 36000
