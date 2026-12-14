"""Submit one Slurm job per validated physics config after a successful smoke test."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]


def main():
    """Retain each accepted job ID immediately, including on partial submission."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('batch', type=Path)
    parser.add_argument('output_root', type=Path)
    args = parser.parse_args()
    batch, outputs = args.batch.resolve(), args.output_root.resolve()
    receipt = json.loads((batch / 'smoke_passed.json').read_text())
    binary_hash = hashlib.sha256((batch / 'build/dam_break').read_bytes()).hexdigest()
    assert binary_hash == receipt['binary_sha256']
    assert len(receipt['configs']) == 11
    jobs_path = batch / 'jobs.json'
    if jobs_path.exists():
        raise FileExistsError('This batch already has submitted jobs; inspect jobs.json')

    # Check all run IDs before submitting any jobs. Existing results must remain
    # intact, and one partial rerun must not accidentally duplicate a full suite.
    for name in receipt['configs']:
        if (outputs / name).exists():
            raise FileExistsError(outputs / name)
    outputs.mkdir(parents=True, exist_ok=True)
    (batch / 'slurm').mkdir(exist_ok=True)
    state = {'output_root': str(outputs), 'batch': str(batch), 'jobs': [], 'state': 'submitting'}
    jobs_path.write_text(json.dumps(state, indent=2) + '\n')
    try:
        for name in sorted(receipt['configs']):
            command = ['sbatch', '--parsable', '--job-name=' + name,
                       '--output=' + str(batch / 'slurm' / (name + '-%j.log')),
                       str(ROOT / 'scripts/hpc/euler_physics.sbatch'),
                       str(ROOT), str(batch), str(outputs), name]
            job = subprocess.check_output(command, text=True).strip().split(';')[0]
            assert job.isdigit(), job
            state['jobs'].append({'experiment': name, 'job_id': job})
            jobs_path.write_text(json.dumps(state, indent=2) + '\n')
            print(name, job, flush=True)
        state['state'] = 'submitted'
    except Exception as error:
        state.update(state='submission_failed', error=str(error))
        raise
    finally:
        jobs_path.write_text(json.dumps(state, indent=2) + '\n')


if __name__ == '__main__':
    main()
