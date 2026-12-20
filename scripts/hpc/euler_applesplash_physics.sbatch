#!/bin/bash -l
#SBATCH --job-name=applesplash-final
#SBATCH --partition=normal.4h
#SBATCH --constraint=EPYC_7H12
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=02:00:00
set -euo pipefail
repo="${1:?isolated prepared worktree}"
batch="${2:?private per-experiment batch with copied build/configs}"
outputs="${3:?production output root}"
case_id="${4:?experiment ID}"
archives="${5:?archive output root}"
provenance="${6:?tested executable provenance}"
cd "$repo"
source scripts/hpc/euler_environment.sh
python3 - "$repo" "$batch" "$case_id" "$provenance" <<'PY'
import hashlib
import json
from pathlib import Path
import sys
repo, batch, name, provenance = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], Path(sys.argv[4])
digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
tested = json.loads(provenance.read_text())
assert digest(batch/'build/dam_break') == tested['executable_sha256']
for path, expected in tested['source_sha256'].items():
    if path == 'CMakeLists.txt' or path.startswith(('src/', 'apps/', 'cmake/')):
        assert digest(repo/path) == expected, 'Compiled source differs: '+path
staged = json.loads((repo/'staging.json').read_text())
for path, expected in staged['files_sha256'].items():
    assert digest(repo/path) == expected, 'Staged source differs: '+path
sys.path.insert(0, str(repo))
from rendering.final_look import load_look
from scripts.hpc.smoke_physics import smoke
look = load_look()
(batch/'frozen_look_verified.json').write_text(json.dumps(look, indent=2)+'\n')
config = batch/'configs'/(name+'.json')
definition = json.loads(config.read_text())
assert definition['time']['duration'] == 8.0
expected_config = json.loads((batch/'prepared.json').read_text())['config_sha256']
assert digest(config) == expected_config
smoke_root = batch/'smoke'
smoke_root.mkdir()
summaries = {}
for label, duration in [('startup', definition['time']['initial_dt']), ('impact_0p6s', .6)]:
    summaries[label] = smoke(batch/'build/dam_break', config, smoke_root/label, duration)
    print(name, label, 'passed', flush=True)
receipt = dict(binary_sha256=digest(batch/'build/dam_break'),
               configs={name:digest(config)}, smoke_summaries=summaries,
               staging_sha256=digest(repo/'staging.json'))
(batch/'smoke_passed.json').write_text(json.dumps(receipt, indent=2)+'\n')
PY
# Reuse the existing managed launcher, provenance, logging and archive behavior.
bash scripts/hpc/euler_physics.sbatch "$repo" "$batch" "$outputs" "$case_id" "$archives"
