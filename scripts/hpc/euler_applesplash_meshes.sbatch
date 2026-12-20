#!/bin/bash -l
#SBATCH --job-name=applesplash-meshes
#SBATCH --partition=normal.4h
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=02:00:00
set -euo pipefail
repo="${1:?repository}"
records="${2:?completed simulation records}"
out="${3:?new per-experiment render root}"
python="${4:?isolated rendering Python}"
cd "$repo"
source scripts/hpc/euler_environment.sh
"$python" rendering/final_look.py
test ! -e "$out"
mkdir -p "$out"
cp rendering/presets/applesplash_final.json "$out/frozen_look.json"
"$python" rendering/rendering_pipeline.py "$records" --sequence --out "$out/raw_meshes"
"$python" rendering/contact.py "$out/raw_meshes" --out "$out/meshes" \
  --profile rendering/presets/apple_contact.json
