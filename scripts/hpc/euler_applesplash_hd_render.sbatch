#!/bin/bash -l
#SBATCH --job-name=applesplash-hd
#SBATCH --partition=normal.4h
#SBATCH --array=0-7
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=03:30:00
set -euo pipefail
repo="${1:?isolated HD rendering worktree}"
sequence="${2:?completed contact-corrected cache}"
out="${3:?new HD output root}"
python="${4:?rendering Python}"
blender="${5:?Blender executable}"
camera_view="${6:-studio}"
cd "$repo"
source scripts/hpc/euler_environment.sh
"$python" rendering/final_look.py
read -r start end fps samples style < <("$python" - "$sequence" "$SLURM_ARRAY_TASK_ID" <<'PY'
import math
from pathlib import Path
import sys
from rendering.mesh_viewer import load_sequence
from rendering.blender_animation import movie_schedule
from rendering.final_look import load_look
_, times = load_sequence(Path(sys.argv[1]))
r = load_look()['render']; n = len(movie_schedule(times,r['fps']))
chunk = math.ceil(n/8); start = int(sys.argv[2])*chunk; end = min(n,start+chunk)
assert start < end, 'Need at least eight movie frames'
print(start,end,r['fps'],r['samples'],r['style'])
PY
)
"$blender" --background --python-exit-code 1 \
  --python "$repo/rendering/blender_animation.py" -- "$sequence" \
  --out "$out/part-$SLURM_ARRAY_TASK_ID" --fps "$fps" --samples "$samples" \
  --resolution 1080p --resolution-percentage 100 --style "$style" \
  --camera-view "$camera_view" \
  --threads "$SLURM_CPUS_PER_TASK" --frame-start "$start" --frame-end "$end" --images-only
