"""Verify the frozen AppleSplash appearance before staging final renders."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PROFILE = ROOT/'rendering/presets/applesplash_final.json'


def load_look():
    look = json.loads(PROFILE.read_text())
    for name, expected in look['files_sha256'].items():
        path = (ROOT/name).resolve()
        if not path.is_relative_to(ROOT) or not path.is_file():
            raise ValueError(f'Frozen look file missing: {name}')
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f'Frozen look changed: {name}; review before updating the receipt')
    return look


if __name__ == '__main__':
    print(json.dumps(load_look(), indent=2))
