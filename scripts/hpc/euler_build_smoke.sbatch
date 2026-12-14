#!/bin/bash -l
#SBATCH --job-name=apple-4ms-build
#SBATCH --partition=normal.4h
#SBATCH --constraint=EPYC_7H12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=00:45:00
set -euo pipefail

# Arguments keep this script independent of a particular home/scratch path.
repo="${1:?repository path}"
build="${2:?build directory}"
batch="${3:?new batch directory}"
cd "$repo"
source scripts/hpc/euler_environment.sh
module list 2> "$batch/modules.log"
lscpu > "$batch/build_hardware.txt"

# Bullet must use the reviewed 3.24 source and double-precision ABI. The JSON
# header is staged before submission, avoiding network access on compute nodes.
cmake -S "$repo" -B "$build" \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DCMAKE_C_COMPILER="$(command -v gcc)" \
  -DCMAKE_CXX_COMPILER="$(command -v g++)" \
  -DAPPLE_ENABLE_OPENMP=ON -DAPPLE_BUILD_VIEWER=OFF \
  -DBULLET_SOURCE_ROOT="$repo/deps/bullet3" \
  -DJSON_INCLUDE_DIR="$repo/deps/json"
cmake --build "$build" --parallel "$SLURM_CPUS_PER_TASK"
ctest --test-dir "$build" --output-on-failure

# All physics configs get a portable one-step startup. The long apple ON case
# also runs for 0.2 simulated seconds before the full queue can be submitted.
python3 scripts/hpc/smoke_physics.py "$build" "$batch"
