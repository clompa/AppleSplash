"""Finished experiment -> cached water meshes -> Blender PNGs -> MP4.

Run: .venv-rendering/bin/python rendering/render_movie.py RECORDS --out NEW_DIRECTORY
"""
import argparse
import json
from pathlib import Path
import shutil
import subprocess

if __package__:
    from .rendering_pipeline import reconstruct_sequence, write_sequence
else:
    from rendering_pipeline import reconstruct_sequence, write_sequence

ROOT = Path(__file__).resolve().parents[1]


def ffmpeg_executable(explicit=None):
    candidate=explicit or shutil.which('ffmpeg')
    if not candidate:
        import imageio_ffmpeg
        candidate=imageio_ffmpeg.get_ffmpeg_exe()
    path=shutil.which(str(candidate))
    if not path:
        raise ValueError('FFmpeg executable is unavailable')
    return str(Path(path).resolve())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--blender', help='Executable; default PATH or workspace portable Blender')
    parser.add_argument('--preset', type=Path, help='Reconstruction override; default experiment settings')
    parser.add_argument('--contact-profile', type=Path, help='Optional visual contact fit; retains raw meshes')
    parser.add_argument('--fps', type=int, default=30)
    parser.add_argument('--samples', type=int, default=32)
    parser.add_argument('--threads',type=int,help='CPU threads; default Slurm allocation or four locally')
    parser.add_argument('--ffmpeg',help='Explicit FFmpeg binary; otherwise PATH or pinned package')
    parser.add_argument('--style', choices=['cutaway','dark_studio'], default='cutaway')
    parser.add_argument('--resolution-percentage', type=int, default=75)
    parser.add_argument('--resolution', choices=['720p','1080p'], default='720p')
    parser.add_argument('--start', type=float)
    parser.add_argument('--end', type=float)
    parser.add_argument('--stride', type=int, default=1)
    args = parser.parse_args()
    if args.fps < 1 or args.samples < 1 or args.stride < 1 or not 1 <= args.resolution_percentage <= 100:
        parser.error('FPS, samples and stride must be positive; resolution percentage must be in [1,100]')
    fallback = ROOT/'.cache/blender/blender-4.5.17-linux-x64/blender'
    blender = shutil.which(args.blender) if args.blender else (shutil.which('blender') or shutil.which(str(fallback)))
    if not blender:
        parser.error('Blender is required; use --blender /path/to/blender')
    ffmpeg=ffmpeg_executable(args.ffmpeg)
    if __package__:
        from .scene_layout import render_threads
    else:
        from scene_layout import render_threads
    threads=render_threads(args.threads)
    records, out = args.records.resolve(), args.out.resolve()
    if out.is_relative_to(records):
        parser.error('Movie output must be outside the source recording')
    preset = json.loads(args.preset.read_text()) if args.preset else None
    contact_settings = None
    if args.contact_profile:
        if __package__:
            from .contact import ContactSettings, correct_sequence
        else:
            from contact import ContactSettings, correct_sequence
        contact_settings = ContactSettings(**json.loads(args.contact_profile.read_text()))
        contact_settings.validate()
    if preset is not None and set(preset)-{'mode','extrusion','reconstruction'}:
        parser.error('Unknown reconstruction preset keys')
    out.mkdir(parents=True, exist_ok=False)
    state = {'status':'reconstructing', 'records':str(records), 'fps':args.fps,
             'samples':args.samples, 'resolution_percentage':args.resolution_percentage,
             'resolution_preset':args.resolution,
             'style':args.style,'threads':threads,'ffmpeg':ffmpeg}
    status = out/'movie.json'
    write_sequence(status, state)
    try:
        reconstruct_sequence(records, out/'meshes', preset, start=args.start, end=args.end,
                             stride=args.stride)
        if contact_settings:
            state['status'] = 'contact_fitting'
            write_sequence(status, state)
            correct_sequence(out/'meshes', contact_settings)
        command = [blender, '--background', '--python-exit-code', '1', '--python',
                   str(ROOT/'rendering/blender_animation.py'), '--', str(out/'meshes'),
                   '--out', str(out/'render'), '--fps', str(args.fps), '--samples', str(args.samples),
                   '--resolution-percentage', str(args.resolution_percentage), '--style',args.style,
                   '--resolution',args.resolution,
                   '--threads',str(threads),'--ffmpeg',ffmpeg]
        state.update(status='rendering', command=command)
        write_sequence(status, state)
        print(f'Rendering movie; progress: {out / "render/status.json"}', flush=True)
        with (out/'blender.log').open('x') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        state.update(status='completed', video=str(out/'render/video.mp4'))
        print(state['video'], flush=True)
    except Exception as error:
        state.update(status='failed', error=str(error))
        raise
    finally:
        write_sequence(status, state)


if __name__ == '__main__':
    main()
