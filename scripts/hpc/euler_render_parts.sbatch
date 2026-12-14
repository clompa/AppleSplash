#!/bin/bash -l
#SBATCH --job-name=apple-render-part
#SBATCH --array=0-1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=00:30:00
set -euo pipefail
repo="${1:?worktree}"
sequence="${2:?existing reconstructed sequence}"
out="${3:?new batch directory}"
blender="${4:?Blender executable}"
source "$repo/scripts/hpc/euler_environment.sh"
# This smoke test has twelve movie frames: [0,6) and [6,12).
start=$((SLURM_ARRAY_TASK_ID * 6))
"$blender" --background --python-exit-code 1 \
  --python "$repo/rendering/blender_animation.py" -- "$sequence" \
  --out "$out/part-$SLURM_ARRAY_TASK_ID" --fps 30 --samples 64 \
  --resolution-percentage 75 --style dark_studio --threads "$SLURM_CPUS_PER_TASK" \
  --frame-start "$start" --frame-end "$((start+6))" --images-only
