"""Print or execute one manifest row through the repository's managed experiment launcher."""
import argparse
import hashlib
import json
import shlex
import subprocess
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('manifest',type=Path)
p.add_argument('--index',type=int,required=True,help='Zero-based array index into manifest rows')
p.add_argument('--build-dir',type=Path,default=ROOT/'build')
p.add_argument('--output-root',type=Path,default=ROOT/'outputs')
p.add_argument('--execute',action='store_true',help='Default prints the exact command only')
a=p.parse_args()
m=json.loads(a.manifest.read_text())
if not 0 <= a.index < len(m['rows']): p.error('index out of range')
r=m['rows'][a.index]
c=(a.manifest.resolve().parent/r['config']).resolve()
if hashlib.sha256(c.read_bytes()).hexdigest()!=r['sha256']: p.error('config hash mismatch')
cmd=[sys.executable,str(ROOT/'scripts/experiment.py'),'run',r['id'],'--config',str(c),
     '--build-dir',str(a.build_dir.resolve()),'--output-root',str(a.output_root.resolve()),'--no-build']
print(shlex.join(cmd),flush=True)
if a.execute:
 if not (a.build_dir/'dam_break').is_file(): p.error('build the simulator first')
 raise SystemExit(subprocess.call(cmd,cwd=ROOT))
