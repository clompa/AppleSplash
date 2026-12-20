#!/bin/bash -l
#SBATCH --job-name=applesplash-render
#SBATCH --partition=normal.4h
#SBATCH --array=0-3
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=02:00:00
set -euo pipefail
repo="${1:?repository}"
sequence="${2:?completed contact-corrected sequence}"
out="${3:?render batch root}"
python="${4:?isolated rendering Python}"
blender="${5:?Blender executable}"
cd "$repo"
source scripts/hpc/euler_environment.sh
"$python" rendering/final_look.py
# Divide the actual movie schedule; no assumption about endpoint rounding or
# exactly uniform simulation output times. Four tasks give ~60 images each.
read -r start end fps samples resolution style < <("$python" - "$sequence" "$SLURM_ARRAY_TASK_ID" <<'PY'
import math
from pathlib import Path
import sys
from rendering.mesh_viewer import load_sequence
from rendering.blender_animation import movie_schedule
from rendering.final_look import load_look
_, times = load_sequence(Path(sys.argv[1]))
r = load_look()['render']; n = len(movie_schedule(times, r['fps']))
chunk = math.ceil(n/4); start = int(sys.argv[2])*chunk; end = min(n, start+chunk)
if start >= end:
    raise ValueError('Need at least four movie frames for this four-part array')
print(start, end, r['fps'], r['samples'], r['resolution_percentage'], r['style'])
PY
)
"$blender" --background --python-exit-code 1 \
  --python "$repo/rendering/blender_animation.py" -- "$sequence" \
  --out "$out/part-$SLURM_ARRAY_TASK_ID" --fps "$fps" --samples "$samples" \
  --resolution-percentage "$resolution" --style "$style" \
  --threads "$SLURM_CPUS_PER_TASK" --frame-start "$start" --frame-end "$end" --images-only
