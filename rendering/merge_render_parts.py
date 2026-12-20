"""Validate rendered frame ranges and encode one complete movie without re-rendering."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess

if __package__:
    from .render_movie import ffmpeg_executable
else:
    from render_movie import ffmpeg_executable


def collect_parts(parts):
    reference = None
    frames = {}
    keys = ('sequence_sha256', 'fps', 'samples', 'resolution_percentage', 'style',
            'script_sha256', 'full_total_images', 'blender_version')
    for directory in parts:
        state = json.loads((directory/'status.json').read_text())
        if state['status'] != 'rendered' or state['completed_images'] != state['total_images']:
            raise ValueError('Every part must have finished rendering')
        settings = {key: state[key] for key in keys}
        # Old caches used the fixed 1280x720 base and recorded only a percentage.
        settings['resolution'] = state.get('resolution',
            [1280*state['resolution_percentage']//100,720*state['resolution_percentage']//100])
        settings['camera_view'] = state.get('camera_view','studio')
        settings['camera'] = state.get('camera')
        if reference is not None and settings != reference:
            raise ValueError('Parts have different inputs or render settings')
        reference = settings
        mapping = json.loads((directory/'frame_mapping.json').read_text())
        expected = list(range(state['frame_start'], state['frame_end']))
        if len(mapping) != len(expected) or len(mapping) != state['total_images']:
            raise ValueError('Part mapping has an incorrect length')
        for number, row in zip(expected, mapping):
            name = f'images/frame_{number:06d}.png'
            image = directory/name
            if row['image'] != name or not image.is_file() or number in frames:
                raise ValueError('Missing, overlapping or misnumbered frames')
            frames[number] = (image, row)
    if reference is None or sorted(frames) != list(range(reference['full_total_images'])):
        raise ValueError('Frame ranges do not cover the complete movie')
    return reference, [frames[n] for n in sorted(frames)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('parts', type=Path, nargs='+')
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    settings, frames = collect_parts([p.resolve() for p in args.parts])
    encoder = ffmpeg_executable()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    (out/'images').mkdir()
    state = dict(settings, status='assembling', parts=[str(p.resolve()) for p in args.parts])
    try:
        for image, row in frames:
            shutil.copy2(image, out/row['image'])
        (out/'frame_mapping.json').write_text(json.dumps([r for _, r in frames], indent=2)+'\n')
        subprocess.run([encoder, '-v', 'error', '-n', '-framerate', str(settings['fps']),
                        '-i', str(out/'images/frame_%06d.png'), '-frames:v', str(len(frames)),
                        '-c:v', 'libx264', '-threads', '2', '-crf', '18', '-pix_fmt', 'yuv420p',
                        '-movflags', '+faststart', str(out/'video.mp4')], check=True)
        import imageio_ffmpeg
        count, seconds = imageio_ffmpeg.count_frames_and_secs(str(out/'video.mp4'))
        if count != len(frames) or abs(seconds-count/settings['fps']) > .001:
            raise ValueError('Encoded frame count or duration is incorrect')
        reader = imageio_ffmpeg.read_frames(str(out/'video.mp4'))
        try:
            metadata = next(reader)
        finally:
            reader.close()
        if list(metadata['size']) != settings['resolution']:
            raise ValueError('Encoded pixel dimensions differ from the render settings')
        state.update(status='completed', frames=count, duration_s=seconds, video=str(out/'video.mp4'))
    except Exception as error:
        state.update(status='failed', error=str(error))
        raise
    finally:
        (out/'status.json').write_text(json.dumps(state, indent=2)+'\n')
    print(json.dumps(state, indent=2))


if __name__ == '__main__':
    main()
