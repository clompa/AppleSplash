#!/bin/bash -l
#SBATCH --job-name=apple-dam-hd-preview
#SBATCH --partition=normal.4h
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2048M
#SBATCH --time=00:20:00
set -euo pipefail
repo="${1:?approved HD worktree}"
records="${2:?completed records}"
out="${3:?new preview output}"
python="${4:?rendering Python}"
blender="${5:?Blender executable}"
movie_frame="${6:-18}"
cd "$repo"
source scripts/hpc/euler_environment.sh
"$python" rendering/final_look.py
test ! -e "$out"
mkdir -p "$out"
# Reconstruct only the initial, selected, and final saved states. The initial
# state anchors the exact full-movie camera; the final state preserves timing.
"$python" - "$records" "$out" "$movie_frame" <<'PY'
import json
from pathlib import Path
import sys
from rendering.blender_animation import movie_schedule
from rendering.rendering_pipeline import select_sequence_frames, reconstruct_frame, sequence_object, write_sequence
from rendering.contact import ContactSettings, correct_sequence
from rendering.final_look import load_look
records,out,n=Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3])
look=load_look();times=select_sequence_frames(records);schedule=movie_schedule(times,look['render']['fps'])
assert 0 <= n < len(schedule)
selected=schedule[n][1];indices=sorted({0,selected,len(times)-1})
cache=out/'meshes';cache.mkdir()
state=dict(status='running',records=str(records),requested_frame_count=len(indices),
           time_selection='Actual states selected from the full movie schedule; preview only',frames=[])
for i in indices:
    directory=cache/f'frame_{i:06d}';m=reconstruct_frame(records,times[i],directory)
    prefix=directory.relative_to(cache)
    state.update(tank=m['tank'],preparation=m['preparation'],preset=m['preset'])
    state['frames'].append(dict(time_s=m['actual_time_s'],mesh=str(prefix/'water.obj'),
        particles=str(prefix/'particles.vtk'),statistics=m['reconstruction']['mesh'],
        mesh_volume_ratio=m.get('mesh_volume_ratio'),
        objects=[sequence_object(obj,prefix) for obj in m.get('objects',[])]))
state['status']='completed';write_sequence(cache/'sequence.json',state)
preview_times=[f['time_s'] for f in state['frames']]
assert preview_times[movie_schedule(preview_times,look['render']['fps'])[n][1]] == times[selected]
correct_sequence(cache,ContactSettings(**json.loads(Path(look['contact_profile']).read_text())))
(out/'selection.json').write_text(json.dumps(dict(movie_frame=n,movie_time_s=schedule[n][0],
    actual_saved_time_s=times[selected],full_sequence_index=selected,
    initial_state_camera=True),indent=2)+'\n')
PY
"$blender" --background --python-exit-code 1 \
  --python "$repo/rendering/blender_animation.py" -- "$out/meshes" \
  --out "$out/render" --fps 30 --samples 64 --resolution 1080p \
  --resolution-percentage 100 --style dark_studio --threads "$SLURM_CPUS_PER_TASK" \
  --frame-start "$movie_frame" --frame-end "$((movie_frame+1))" --images-only
"$python" - "$out" "$movie_frame" <<'PY'
import json
from pathlib import Path
import shutil
import struct
import sys
out,n=Path(sys.argv[1]),int(sys.argv[2]);source=out/'render/images'/f'frame_{n:06d}.png'
state=json.loads((out/'render/status.json').read_text())
assert state['status']=='rendered' and state['completed_images']==1 and state['resolution']==[1920,1080]
with source.open('rb') as stream:header=stream.read(24)
assert struct.unpack('>II',header[16:24])==(1920,1080)
shutil.copy2(source,out/'preview.png')
PY
