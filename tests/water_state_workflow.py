"""End-to-end managed-run test: water inputs must be frozen and rerunnable."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

binary = Path(sys.argv[1]).resolve()
root = Path(__file__).resolve().parents[1]


def run(*args):
    subprocess.run([str(a) for a in args], check=True, capture_output=True, text=True)


with tempfile.TemporaryDirectory(prefix='apple-water-workflow-') as temp:
    folder = Path(temp)
    config = {
        'dimension': 3,
        'scene': {'tank': {'min':[0,0,0], 'max':[.2,.3,.2]},
                  'fluid_block': {'min':[0,0,0], 'max':[.1,.1,.1]}},
        'sampling': {'particle_spacing':.025, 'expected_particle_count':64},
        'solver': {'density_tolerance':1e-4,'divergence_tolerance':1e-3,'max_iterations':1000},
        'time': {'duration':.004,'initial_dt':.001,'max_dt':.001,'adaptive':False},
        'output': {'frame_interval':.001,'save_water_state':True}}
    source = folder/'prepare.json'
    source.write_text(json.dumps(config))
    run(binary, source, folder/'prepared')
    water = folder/'prepared/water_state.json'
    assert water.is_file()
    config['scene']['water_state'] = 'prepared/water_state.json'
    config['output']['save_water_state'] = False
    start = folder/'start.json'
    start.write_text(json.dumps(config))
    run(sys.executable, root/'scripts/experiment.py', 'run', 'loaded_water',
        '--config', start, '--output-root', folder/'runs', '--build-dir', binary.parent, '--no-build')
    result = folder/'runs/loaded_water'
    provenance = json.loads((result/'provenance.json').read_text())
    assert provenance['initial_water_state_sha256'] == hashlib.sha256(water.read_bytes()).hexdigest()
    assert (result/'initial_water_state.json').is_file()
    assert (result/'records/initial_water_state.json').is_file()
    assert json.loads((result/'records/summary.json').read_text())['status'] == 'completed'
    water.rename(water.with_suffix('.original'))
    run(binary, result/'records/config.json', folder/'rerun')
    assert json.loads((folder/'rerun/summary.json').read_text())['status'] == 'completed'
    # Loading did not reset water to the regular lattice or erase its small velocities.
    saved = json.loads((result/'records/initial_water_state.json').read_text())
    first_frame = (result/'records/frames/frame_000000.csv').read_text().splitlines()[1].split(',')
    assert [float(x) for x in first_frame[1:4]] == saved['particles'][0]['position']
    assert [float(v) for v in first_frame[4:7]] == saved['particles'][0]['velocity']
print('Managed water input frozen, hashed and rerun after original moved')
