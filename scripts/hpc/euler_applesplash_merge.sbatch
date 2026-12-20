#!/bin/bash -l
#SBATCH --job-name=applesplash-merge
#SBATCH --partition=normal.4h
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=1024M
#SBATCH --time=00:10:00
set -euo pipefail
repo="${1:?repository}"
out="${2:?render batch root}"
python="${3:?isolated rendering Python}"
cd "$repo"
source scripts/hpc/euler_environment.sh
"$python" rendering/merge_render_parts.py \
  "$out/part-0" "$out/part-1" "$out/part-2" "$out/part-3" --out "$out/merged"
