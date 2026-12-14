#!/bin/bash -l
#SBATCH --job-name=apple-render-merge
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=1024M
#SBATCH --time=00:05:00
set -euo pipefail
repo="${1:?worktree}"
out="${2:?batch directory}"
python="${3:?isolated Python}"
"$python" "$repo/rendering/merge_render_parts.py" \
  "$out/part-0" "$out/part-1" --out "$out/merged"
