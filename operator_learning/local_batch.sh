#!/usr/bin/env bash
# Learning campaign only. The repository launcher still owns builds and run folders.
# No arguments runs ONE 4-second drop from the minimal suite; see README.md.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" OMP_DYNAMIC="${OMP_DYNAMIC:-FALSE}"
exec python3 -u "$here/training_batch.py" "$@"
