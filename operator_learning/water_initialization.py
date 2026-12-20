"""Make water-only preparation configs, or attach a saved state to a drop config.

This script only writes JSON. The existing simulator and local_batch.sh still run it.
The C++ loader performs tank/material/resolution and overlap validation.
"""
import argparse
import json
import os
import math
from pathlib import Path
from generate_dataset import scene


def write_new(path, config):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x') as output:  # Never overwrite an existing experiment definition.
        output.write(json.dumps(config, indent=2) + '\n')


def prepare(path, resolution, duration):
    if not math.isfinite(duration) or duration <= 0:
        raise ValueError("Preparation duration must be finite and positive")
    config = scene((0.16, 0.16), 0.06, resolution, duration)
    config['scene']['objects'] = []
    config['output']['save_water_state'] = True
    write_new(path, config)


def attach(source, water, destination):
    config = json.loads(source.read_text())
    if not water.is_file():
        raise ValueError(f'Water state does not exist: {water}')
    # Both inputs remain relative to the NEW config, even if directories differ.
    for body in config['scene'].get('objects', []):
        if body.get('shape') == 'mesh':
            asset = (source.parent / body['asset']).resolve()
            body['asset'] = os.path.relpath(asset, destination.parent)
    config['scene']['water_state'] = os.path.relpath(water.resolve(), destination.parent)
    config['output']['save_water_state'] = False
    write_new(destination, config)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    prep = commands.add_parser('prepare', help='Create a water-only preparation config')
    prep.add_argument('--resolution', choices=['coarse', 'train', 'fine'], default='train')
    prep.add_argument('--duration', type=float, default=2.0, help='Preparation time; check motion afterward')
    prep.add_argument('--output', type=Path, required=True)
    load = commands.add_parser('attach', help='Copy a scene config with a water-state input')
    load.add_argument('--config', type=Path, required=True)
    load.add_argument('--water-state', type=Path, required=True)
    load.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if args.command == 'prepare':
        prepare(args.output.resolve(), args.resolution, args.duration)
    else:
        attach(args.config.resolve(), args.water_state.resolve(), args.output.resolve())
