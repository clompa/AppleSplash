"""Run one short, isolated simulation-to-video acceptance test after the build."""
import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--blender', type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    receipt = out / 'smoke.json'
    state = {'status': 'preparing', 'job_id': os.environ.get('SLURM_JOB_ID'),
             'started_at': datetime.now(timezone.utc).isoformat(), 'timings_s': {},
             'commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip()}
    # Refuse to reuse an output even if its previous job failed.
    with receipt.open('x') as stream:
        json.dump(state, stream, indent=2)

    def save():
        temporary = receipt.with_suffix('.tmp')
        temporary.write_text(json.dumps(state, indent=2) + '\n')
        temporary.replace(receipt)

    def run(stage, command):
        state['status'] = stage
        save()
        start = time.monotonic()
        print(f'{stage}: starting', flush=True)
        try:
            subprocess.run(command, cwd=ROOT, check=True)
        finally:
            state['timings_s'][stage] = time.monotonic() - start
            save()

    try:
        source = ROOT / 'experiments/applesplash/03_drop_roomy_warm_v2_pilot.json'
        config = json.loads(source.read_text())
        config['time']['duration'] = 0.4
        for obj in config['scene']['objects']:
            if obj.get('shape') == 'mesh':
                obj['asset'] = str((source.parent / obj['asset']).resolve())
        config_path = out / 'smoke_config.json'
        config_path.write_text(json.dumps(config, indent=2) + '\n')
        run('simulation', [sys.executable, str(ROOT / 'scripts/experiment.py'), 'run', 'smoke',
                           '--config', str(config_path), '--build-dir', str(args.build.resolve()),
                           '--output-root', str(out / 'simulation'), '--no-build'])
        records = out / 'simulation/smoke/records'
        summary = json.loads((records / 'summary.json').read_text())
        if summary['status'] != 'completed':
            raise RuntimeError(f'Simulation did not complete: {summary["status"]}')
        run('reconstruction_and_render', [sys.executable, str(ROOT / 'rendering/render_movie.py'),
                                         str(records), '--out', str(out / 'movie'),
                                         '--blender', str(args.blender.resolve()), '--fps', '30',
                                         '--samples', '64', '--resolution-percentage', '75',
                                         '--style', 'dark_studio'])
        status = json.loads((out / 'movie/render/status.json').read_text())
        if status['status'] != 'completed' or status['completed_images'] != 12:
            raise RuntimeError('Expected 12 completed rendered images')
        images = sorted((out / 'movie/render/images').glob('frame_*.png'))
        if len(images) != 12:
            raise RuntimeError('Expected exactly 12 PNGs')
        for image in images:
            with image.open('rb') as stream:
                header = stream.read(24)
            if header[:8] != b'\x89PNG\r\n\x1a\n' or struct.unpack('>II', header[16:24]) != (960, 540):
                raise RuntimeError(f'Unexpected image format/dimensions: {image}')
        import imageio_ffmpeg
        video = out / 'movie/render/video.mp4'
        count, seconds = imageio_ffmpeg.count_frames_and_secs(str(video))
        reader = imageio_ffmpeg.read_frames(str(video))
        try:
            metadata = next(reader)
        finally:
            reader.close()
        if count != 12 or abs(seconds - 0.4) > 0.001 or tuple(metadata['size']) != (960, 540):
            raise RuntimeError(f'Unexpected encoded video: {count} frames, {seconds}s, {metadata}')
        state.update(status='completed', video=str(video), frames=count,
                     duration_s=seconds, resolution=[960, 540], render_threads=status['threads'],
                     blender_version=status['blender_version'])
    except Exception as error:
        state.update(status='failed', error=str(error))
        raise
    finally:
        state['finished_at'] = datetime.now(timezone.utc).isoformat()
        save()
    print(json.dumps(state, indent=2), flush=True)


if __name__ == '__main__':
    main()
