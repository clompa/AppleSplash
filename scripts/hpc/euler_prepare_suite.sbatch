#!/bin/bash -l
#SBATCH --job-name=apple-8ms-smoke
#SBATCH --partition=normal.4h
#SBATCH --constraint=EPYC_7H12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=00:15:00
set -euo pipefail
repo="${1:?repository}"
tested_build="${2:?previously tested build}"
batch="${3:?new batch directory}"
provenance="${4:?previous run provenance}"
cd "$repo"
source scripts/hpc/euler_environment.sh
module list 2> "$batch/modules.log"
lscpu > "$batch/build_hardware.txt"

# Preserve exact numerical comparability with the 4 ms batch. The checker first
# verifies that the executable and every compiled project input still match.
python3 scripts/hpc/smoke_physics.py "$tested_build" "$batch" \
  --suite "$repo/experiments/final_presentation_v2_8ms" --count 15 \
  --impact-prefix fp2_8ms_10_ --verify-source "$provenance"
