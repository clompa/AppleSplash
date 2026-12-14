"""Optional visual assets keyed by physical source hash, copied with render inputs."""
import hashlib
import json
from pathlib import Path
import shutil

ASSET_SOURCES = Path(__file__).resolve().parents[1]/'assets/sources'


def checked_files(root, appearance):
    root = Path(root).resolve()
    files = {}
    if appearance['visual_scene'] not in appearance['files']:
        raise ValueError('Visual scene must be included in appearance files')
    for name, expected in appearance['files'].items():
        path = (root/name).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            raise ValueError('Appearance files must remain inside the asset directory')
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f'Appearance file hash mismatch: {name}')
        files[name] = path
    return files


def find_appearance(source_sha):
    if not source_sha:
        return None
    matches = []
    for path in sorted(ASSET_SOURCES.glob('*/appearance.json')):
        data = json.loads(path.read_text())
        if data['physical_source_sha256'] == source_sha:
            checked_files(path.parent, data)
            matches.append(data | {'source_directory':str(path.parent),
                                   'profile_sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
    if len(matches) > 1:
        raise ValueError('More than one appearance matches the physical source')
    return matches[0] if matches else None


def export_appearance(appearance, out, index):
    prefix = Path('objects')/f'appearance_{index:03d}'
    files = checked_files(appearance['source_directory'], appearance)
    for name, source in files.items():
        target = out/prefix/name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
    return {k:v for k,v in appearance.items() if k != 'source_directory'} | {
        'visual_scene':str(prefix/appearance['visual_scene']),
        'files':{str(prefix/name):digest for name,digest in appearance['files'].items()}}
