"""Smoke-test a declared config suite, then freeze its validated executable."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]


def digest(path):
    """Hash bytes rather than inferring provenance from a filename."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def smoke(binary, source, output, duration, backend='OpenMP'):
    """Shorten only this test copy, preserving the production numerical controls."""
    definition = json.loads(source.read_text())
    definition['time']['duration'] = duration
    definition['output']['write_frames'] = False
    for body in definition['scene'].get('objects', []):
        body['asset'] = str((source.parent / body['asset']).resolve())
    config = output.with_suffix('.json')
    config.write_text(json.dumps(definition, indent=2) + '\n')
    with output.with_suffix('.log').open('w') as log:
        subprocess.run([str(binary), str(config), str(output)], check=True,
                       cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)

    # Numerical completion is checked separately from process exit. A finite
    # startup alone must not hide an unconverged pressure solve.
    summary = json.loads((output / 'summary.json').read_text())
    assert summary['status'] == 'completed', summary
    assert summary['density_nonconverged_steps'] == 0, summary
    assert summary['divergence_nonconverged_steps'] == 0, summary
    metadata = json.loads((output / 'metadata.json').read_text())
    assert metadata['parallel']['backend'] == backend, metadata['parallel']
    return summary


def main():
    """Publish the success receipt only after every startup and impact check passes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('build', type=Path)
    parser.add_argument('batch', type=Path)
    parser.add_argument('--suite', type=Path, default=ROOT / 'experiments/final_presentation_v2_4ms')
    parser.add_argument('--count', type=int, default=11)
    parser.add_argument('--impact-prefix', default='fp2_4ms_10_')
    parser.add_argument('--verify-source', type=Path)
    args = parser.parse_args()
    build, batch = args.build.resolve(), args.batch.resolve()
    cases = sorted(args.suite.resolve().glob('*.json'))
    assert len(cases) == args.count

    # Reusing a tested executable is safe only when its compiled project inputs
    # still match. Presentation/HPC scripts can change without changing physics.
    if args.verify_source:
        provenance = json.loads(args.verify_source.read_text())
        assert digest(build / 'dam_break') == provenance['executable_sha256']
        for name, expected in provenance['source_sha256'].items():
            if name == 'CMakeLists.txt' or name.startswith(('src/', 'apps/', 'cmake/')):
                assert digest(ROOT / name) == expected, f'Compiled source changed: {name}'
    test_root = batch / 'smoke'
    test_root.mkdir()
    summaries = {}
    for config in cases:
        initial_dt = json.loads(config.read_text())['time']['initial_dt']
        summaries[config.stem] = smoke(build / 'dam_break', config,
                                        test_root / config.stem, initial_dt)
        print('Startup passed:', config.stem, flush=True)
    hardest = next(path for path in cases if path.stem.startswith(args.impact_prefix))
    summaries['apple_impact_0p2s'] = smoke(build / 'dam_break', hardest,
                                         test_root / 'apple_impact_0p2s', 0.2)

    # Each full job reads a private config and the exact executable that passed.
    # Absolute asset paths keep these frozen copies independent of their new base.
    (batch / 'build').mkdir()
    (batch / 'configs').mkdir()
    shutil.copy2(build / 'dam_break', batch / 'build/dam_break')
    shutil.copy2(build / 'CMakeCache.txt', batch / 'build/CMakeCache.txt')
    frozen_hashes = {}
    for source in cases:
        definition = json.loads(source.read_text())
        for body in definition['scene'].get('objects', []):
            body['asset'] = str((source.parent / body['asset']).resolve())
        target = batch / 'configs' / source.name
        target.write_text(json.dumps(definition, indent=2) + '\n')
        frozen_hashes[source.stem] = digest(target)
    receipt = {'binary_sha256': digest(batch / 'build/dam_break'),
               'git_head': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
               'configs': frozen_hashes, 'smoke_summaries': summaries}
    (batch / 'smoke_passed.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print('All startup checks and the 0.2 s apple impact passed.', flush=True)


if __name__ == '__main__':
    main()
