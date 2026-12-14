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
    parser.add_argument('--archive-root', type=Path)
    parser.add_argument('--openmp-benchmark', help='Config ID to run serial, then with 4 and 8 threads')
    args = parser.parse_args()
    batch, outputs = args.batch.resolve(), args.output_root.resolve()
    receipt = json.loads((batch / 'smoke_passed.json').read_text())
    binary_hash = hashlib.sha256((batch / 'build/dam_break').read_bytes()).hexdigest()
    assert binary_hash == receipt['binary_sha256']
    assert receipt['configs']
    archive_root = args.archive_root.resolve() if args.archive_root else batch / 'archives'
    if args.openmp_benchmark:
        assert args.openmp_benchmark in receipt['configs']
    normal = [name for name in sorted(receipt['configs']) if name != args.openmp_benchmark]
    benchmark_ids = [args.openmp_benchmark + suffix for suffix in ('_serial', '_omp04', '_omp08')] if args.openmp_benchmark else []
    jobs_path = batch / 'jobs.json'
    if jobs_path.exists():
        raise FileExistsError('This batch already has submitted jobs; inspect jobs.json')

    # Check all run IDs before submitting any jobs. Existing results must remain
    # intact, and one partial rerun must not accidentally duplicate a full suite.
    for name in normal + benchmark_ids:
        if (outputs / name).exists():
            raise FileExistsError(outputs / name)
    outputs.mkdir(parents=True, exist_ok=True)
    (batch / 'slurm').mkdir(exist_ok=True)
    archive_root.mkdir(parents=True, exist_ok=True)
    state = {'output_root': str(outputs), 'archive_root': str(archive_root), 'batch': str(batch),
             'run_count': len(normal) + len(benchmark_ids), 'jobs': [], 'state': 'submitting'}
    jobs_path.write_text(json.dumps(state, indent=2) + '\n')
    try:
        for name in normal:
            command = ['sbatch', '--parsable', '--job-name=' + name,
                       '--output=' + str(batch / 'slurm' / (name + '-%j.log')),
                       str(ROOT / 'scripts/hpc/euler_physics.sbatch'),
                       str(ROOT), str(batch), str(outputs), name, str(archive_root)]
            job = subprocess.check_output(command, text=True).strip().split(';')[0]
            assert job.isdigit(), job
            state['jobs'].append({'experiment': name, 'job_id': job})
            jobs_path.write_text(json.dumps(state, indent=2) + '\n')
            print(name, job, flush=True)
        # Run the OpenMP variants sequentially inside one allocation, keeping the
        # CPU model and physical node fixed. The serial build happens before timing.
        if args.openmp_benchmark:
            command = ['sbatch', '--parsable', '--job-name=apple-8ms-openmp',
                       '--output=' + str(batch / 'slurm/openmp-%j.log'),
                       str(ROOT / 'scripts/hpc/euler_openmp.sbatch'),
                       str(ROOT), str(batch), str(outputs), str(archive_root), args.openmp_benchmark]
            job = subprocess.check_output(command, text=True).strip().split(';')[0]
            assert job.isdigit(), job
            state['jobs'].append({'experiment': args.openmp_benchmark, 'experiments': benchmark_ids, 'job_id': job})
            jobs_path.write_text(json.dumps(state, indent=2) + '\n')
            print('Sequential OpenMP benchmark', job, flush=True)
        state['state'] = 'submitted'
    except Exception as error:
        state.update(state='submission_failed', error=str(error))
        raise
    finally:
        jobs_path.write_text(json.dumps(state, indent=2) + '\n')


if __name__ == '__main__':
    main()
