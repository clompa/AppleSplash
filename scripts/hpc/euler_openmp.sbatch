#!/bin/bash -l
#SBATCH --job-name=apple-8ms-openmp
#SBATCH --partition=normal.4h
#SBATCH --constraint=EPYC_7H12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=03:00:00
set -euo pipefail
repo="${1:?repository}"
batch="${2:?batch directory}"
output_root="${3:?output root}"
archive_root="${4:?archive root}"
config_id="${5:?benchmark config ID}"
cd "$repo"
source scripts/hpc/euler_environment.sh
build="$batch/build-serial"

# Build a true serial executable on this same node. Compilation and its tests
# precede all three measured runs and are excluded from physics-step timings.
cmake -S "$repo" -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DCMAKE_C_COMPILER="$(command -v gcc)" -DCMAKE_CXX_COMPILER="$(command -v g++)" \
  -DAPPLE_ENABLE_OPENMP=OFF -DAPPLE_BUILD_VIEWER=OFF \
  -DBULLET_SOURCE_ROOT="$repo/deps/bullet3" -DJSON_INCLUDE_DIR="$repo/deps/json"
cmake --build "$build" --parallel "$SLURM_CPUS_PER_TASK" \
  --target dam_break dfsph_tests parallel_tests operator_audit
ctest --test-dir "$build" -R '^(dfsph|parallel|operator_audit)$' --output-on-failure

# Confirm that the serial backend can run the actual benchmark config. Its proof
# binds the serial binary to exactly the same frozen config hashes as OpenMP.
python3 - "$batch" "$config_id" <<'PY'
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path.cwd() / 'scripts/hpc'))
from smoke_physics import smoke, digest
batch, name = Path(sys.argv[1]), sys.argv[2]
summary = smoke(batch / 'build-serial/dam_break', batch / 'configs' / (name + '.json'),
                batch / 'smoke/serial_benchmark', 0.2, backend='serial')
receipt = json.loads((batch / 'smoke_passed.json').read_text())
receipt.update(binary_sha256=digest(batch / 'build-serial/dam_break'), serial_smoke=summary)
(batch / 'serial_passed.json').write_text(json.dumps(receipt, indent=2) + '\n')
PY

# All three cases use one CPU allocation, identical numerical settings and no
# frame output. Each retains its own console, timing data, provenance and archive.
export APPLE_SLURM_LOG="$batch/slurm/openmp-$SLURM_JOB_ID.log"
bash scripts/hpc/euler_physics.sbatch "$repo" "$batch" "$output_root" \
  "${config_id}_serial" "$archive_root" serial 1 "$config_id"
bash scripts/hpc/euler_physics.sbatch "$repo" "$batch" "$output_root" \
  "${config_id}_omp04" "$archive_root" parallel 4 "$config_id"
bash scripts/hpc/euler_physics.sbatch "$repo" "$batch" "$output_root" \
  "${config_id}_omp08" "$archive_root" parallel 8 "$config_id"
