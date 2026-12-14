#!/bin/bash -l
#SBATCH --job-name=apple-render-smoke
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=01:00:00
set -euo pipefail

# Use a detached, pinned worktree and entirely new build/output directories.
# deps is an existing checkout used ONLY for its read-only Bullet/JSON sources.
repo="${1:?isolated worktree}"
build="${2:?new build directory}"
batch="${3:?batch directory created before sbatch}"
python="${4:?isolated environment Python}"
blender="${5:?Blender 4.5 executable}"
deps="${6:?existing dependency checkout}"
test ! -e "$build"
cd "$repo"
source scripts/hpc/euler_environment.sh
module list 2> "$batch/modules.log"
lscpu > "$batch/hardware.txt"
git rev-parse HEAD > "$batch/commit.txt"
date -u +%FT%TZ > "$batch/build_started_at.txt"
trap 'echo "Failed at line $LINENO (exit $?)" >&2' ERR

cmake -S "$repo" -B "$build" \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DCMAKE_C_COMPILER="$(command -v gcc)" \
  -DCMAKE_CXX_COMPILER="$(command -v g++)" \
  -DAPPLE_ENABLE_OPENMP=ON -DAPPLE_BUILD_VIEWER=OFF \
  -DBULLET_SOURCE_ROOT="$deps/deps/bullet3" \
  -DJSON_INCLUDE_DIR="$deps/deps/json"
cmake --build "$build" --parallel "$SLURM_CPUS_PER_TASK"
ctest --test-dir "$build" --output-on-failure
date -u +%FT%TZ > "$batch/build_completed_at.txt"
"$python" -u scripts/hpc/render_smoke.py \
  --build "$build" --out "$batch" --blender "$blender"
