#!/bin/bash -l
#SBATCH --partition=normal.4h
#SBATCH --constraint=EPYC_7H12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=02:00:00
set -euo pipefail

repo="${1:?repository path}"
batch="${2:?batch directory}"
output_root="${3:?output root}"
experiment_id="${4:?experiment ID}"
cd "$repo"
source scripts/hpc/euler_environment.sh

# Every experiment retains its own numerical log. Copy the scheduler log into
# the same run folder on completion, while keeping the batch's central index.
copy_job_log() {
  if [[ -d "$output_root/$experiment_id" ]]; then
    cp "$batch/slurm/$experiment_id-$SLURM_JOB_ID.log" \
       "$output_root/$experiment_id/slurm.log"
  fi
}
trap copy_job_log EXIT

# Refuse to run a different executable/config than the successful smoke test.
python3 - "$batch" "$experiment_id" <<'PY'
import hashlib
import json
from pathlib import Path
import sys
batch, name = Path(sys.argv[1]), sys.argv[2]
receipt = json.loads((batch / 'smoke_passed.json').read_text())
assert hashlib.sha256((batch / 'build/dam_break').read_bytes()).hexdigest() == receipt['binary_sha256']
assert hashlib.sha256((batch / 'configs' / (name + '.json')).read_bytes()).hexdigest() == receipt['configs'][name]
PY

# The managed launcher freezes input, executable, source and verified mesh assets
# under outputs/<ID>, and returns only after this experiment completes.
lscpu > "$batch/slurm/$experiment_id-hardware.txt"
srun --ntasks=1 python3 scripts/experiment.py run "$experiment_id" \
  --config "$batch/configs/$experiment_id.json" \
  --build-dir "$batch/build" --output-root "$output_root" --no-build

# Preserve scheduler allocation and the compiler/runtime modules for comparison.
python3 - "$output_root/$experiment_id" <<'PY'
import json
import os
from pathlib import Path
import socket
import sys
keys = ['SLURM_JOB_ID', 'SLURM_JOB_NODELIST', 'SLURM_CPUS_PER_TASK',
        'OMP_NUM_THREADS', 'OMP_DYNAMIC', 'OMP_PLACES', 'OMP_PROC_BIND', 'LOADEDMODULES']
(Path(sys.argv[1]) / 'euler_environment.json').write_text(json.dumps({
    'hostname': socket.gethostname(), **{key: os.environ.get(key) for key in keys}}, indent=2) + '\n')
PY

# Raw frames are large and scratch is temporary. Preserve a compressed complete
# run in home storage after numerical completion; timing uses the recorder's
# step_wall_seconds and therefore excludes this archive work.
copy_job_log
mkdir -p "$batch/archives"
archive="$batch/archives/$experiment_id.tar.gz"
test ! -e "$archive"
tar -czf "$archive.part" -C "$output_root" "$experiment_id"
mv "$archive.part" "$archive"
sha256sum "$archive" > "$archive.sha256"
