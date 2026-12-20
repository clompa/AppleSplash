#!/bin/bash -l
#SBATCH --job-name=applesplash-hd-merge
#SBATCH --partition=normal.4h
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=00:15:00
set -euo pipefail
repo="${1:?isolated HD rendering worktree}"
out="${2:?HD output root}"
python="${3:?rendering Python}"
cd "$repo"
source scripts/hpc/euler_environment.sh
parts=("$out"/part-[0-7])
test "${#parts[@]}" -eq 8
"$python" rendering/merge_render_parts.py "${parts[@]}" --out "$out/merged"
