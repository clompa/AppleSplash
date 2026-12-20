#!/bin/bash -l
#SBATCH --job-name=applesplash-final-prepare
#SBATCH --partition=normal.4h
#SBATCH --constraint=EPYC_7H12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=00:30:00
set -euo pipefail
repo="${1:?repository}"
tested_build="${2:?previously tested OpenMP build}"
batch="${3:?new batch directory with slurm/ already created}"
provenance="${4:?previous tested run provenance.json}"
python="${5:?isolated rendering Python with mesh-sampling extra}"
cd "$repo"
source scripts/hpc/euler_environment.sh
module list 2> "$batch/modules.log"
lscpu > "$batch/build_hardware.txt"
"$python" rendering/final_look.py > "$batch/frozen_look_verified.json"
python3 scripts/hpc/smoke_physics.py "$tested_build" "$batch" \
  --suite "$repo/experiments/applesplash_final" --count 2 \
  --impact-prefix as_final_01_ --verify-source "$provenance"

# Withhold the submitter's receipt until both resolutions have reached the
# submerged part of the trajectory. Production configs retain all eight seconds.
mv "$batch/smoke_passed.json" "$batch/smoke_passed.pending.json"
python3 - "$repo" "$tested_build" "$batch" <<'PY'
import json
from pathlib import Path
import sys
repo, build, batch = map(Path, sys.argv[1:])
sys.path.insert(0, str(repo))
from scripts.hpc.smoke_physics import smoke
receipt = json.loads((batch/'smoke_passed.pending.json').read_text())
for config in sorted((repo/'experiments/applesplash_final').glob('*.json')):
    receipt['smoke_summaries'][config.stem+'_impact_0p6s'] = smoke(
        build/'dam_break', config, batch/'smoke'/(config.stem+'_impact_0p6s'), .6)
(batch/'smoke_passed.json').write_text(json.dumps(receipt, indent=2)+'\n')
(batch/'smoke_passed.pending.json').unlink()
PY
