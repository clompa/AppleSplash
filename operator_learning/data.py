"""The learning data contract: physical state, training-only scales and sampled pairs.

Water is [displacement xyz, velocity xyz]. Sphere is [center xyz, velocity xyz,
quaternion wxyz, angular velocity xyz]. Broadcasting is left to the model.
"""
import hashlib
import json
from pathlib import Path
from typing import NamedTuple

import numpy as np


class State(NamedTuple):
    water: object       # Tensor [batch, particles, 6], in SI units.
    sphere: object      # Tensor [batch, 13], in SI units, unit quaternion.


class Trajectory:
    def __init__(self, directory):
        self.directory = Path(directory)
        self.metadata = json.loads((self.directory / 'metadata.json').read_text())
        if self.metadata['schema_version'] != 1:
            raise ValueError('Unsupported learning-array schema')
        manifest = json.loads((self.directory.parent / 'manifest.json').read_text())
        if (self.metadata['case'] not in manifest['rows'] or
                self.metadata['campaign'] != manifest['campaign'] or
                self.metadata['teacher_source_sha256'] != manifest['teacher_source_sha256']):
            raise ValueError('Export labels/source no longer match the frozen dataset manifest')
        for name, checksum in self.metadata['array_sha256'].items():
            with (self.directory / name).open('rb') as source:
                if hashlib.file_digest(source, 'sha256').hexdigest() != checksum:
                    raise ValueError(f'Corrupted exported array: {self.directory / name}')
        self.case = self.metadata['case']
        self.reference = np.load(self.directory / 'reference.npy', mmap_mode='r')
        self.water = np.load(self.directory / 'water.npy', mmap_mode='r')
        self.sphere = np.load(self.directory / 'sphere.npy', mmap_mode='r')
        self.time = np.load(self.directory / 'time.npy')
        self.initial_center = np.array(self.metadata['initial_sphere_center'], dtype=np.float32)
        expected = (len(self.time), len(self.reference), 6)
        if (self.water.shape != expected or self.sphere.shape != (len(self.time), 13)
                or len(self.time) < 2 or not np.all(np.diff(self.time) > 0)):
            raise ValueError(f'Invalid exported trajectory: {directory}')
        if not np.isfinite(self.time).all() or not np.all(self.water[0, :, :3] == 0):
            raise ValueError(f'Invalid time/initial displacement: {directory}')

    def state(self, index, device):
        # Copy read-only mmap slices before handing them to PyTorch.
        import torch
        return State(torch.tensor(np.array(self.water[index]), device=device).unsqueeze(0),
                     torch.tensor(np.array(self.sphere[index]), device=device).unsqueeze(0))


def load_split(dataset, split):
    trajectories = []
    for path in sorted(Path(dataset).glob('*/metadata.json')):
        if path.parent.name.startswith('.'):
            continue  # Ignore an interrupted exporter temporary directory.
        metadata = json.loads(path.read_text())
        if path.parent.name != metadata['case']['id']:
            raise ValueError(f'Export directory does not match its case ID: {path.parent}')
        if metadata['case']['split'] == split and metadata['case']['resolution'] == 'train':
            trajectories.append(Trajectory(path.parent))
    if not trajectories:
        raise ValueError(f'No exported {split} trajectories in {dataset}')
    first = trajectories[0]
    for trajectory in trajectories[1:]:
        for key in ['campaign', 'water_sha256', 'teacher_source_sha256', 'fixed_dt', 'duration']:
            if trajectory.metadata[key] != first.metadata[key]:
                raise ValueError(f'Mixed teacher/data policies: {key}')
        if not np.array_equal(trajectory.reference, first.reference):
            raise ValueError('This training split must share its prepared reference water')
    return trajectories


def fit_statistics(trajectories, debug=False):
    """Streaming statistics; validation/test frames can never set training scales."""
    allowed = 'calibration' if debug else 'train'
    if any(t.case['split'] != allowed for t in trajectories):
        raise ValueError(f'Statistics must use only {allowed} releases')
    water_sum = np.zeros(6)
    water_square_sum = np.zeros(6)
    count = 0
    bodies = []
    for trajectory in trajectories:
        for start in range(0, len(trajectory.time), 8):
            block = np.asarray(trajectory.water[start:start + 8], dtype=np.float64)
            water_sum += block.sum(axis=(0, 1))
            water_square_sum += (block * block).sum(axis=(0, 1))
            count += block.shape[0] * block.shape[1]
        bodies.append(np.asarray(trajectory.sphere, dtype=np.float64))
    water_mean = water_sum / count
    water_std = np.sqrt(np.maximum(0, water_square_sum / count - water_mean**2))
    bodies = np.concatenate(bodies)
    mean = np.concatenate([water_mean, bodies.mean(axis=0)])
    scale = np.concatenate([water_std, bodies.std(axis=0)])
    floors = np.array([.001]*3 + [.01]*3 + [.001]*3 + [.01]*3 + [1.0]*4 + [.01]*3)
    scale = np.maximum(scale, floors)
    # Quaternions remain unit values at the model input and in residual output.
    mean[12:16] = 0
    scale[12:16] = 1
    return {'mean': mean.tolist(), 'scale': scale.tolist(),
            'rotation_scale': max(.01, float(np.linalg.norm(bodies[:, 6:10].std(axis=0)))),
            'split': allowed, 'cases': [t.case['id'] for t in trajectories]}


class PairSampler:
    """Sample all2all transitions without storing pairs or expanding disk arrays."""
    def __init__(self, trajectories, seed=0):
        self.trajectories = trajectories
        self.rng = np.random.default_rng(seed)

    def sample(self):
        trajectory = self.trajectories[self.rng.integers(len(self.trajectories))]
        last = len(trajectory.time) - 1
        mode = self.rng.random()
        if mode < .10:
            return trajectory, 0, int(self.rng.integers(1, last + 1))
        phase = self.rng.choice(3, p=[.20, .55, .25])
        lo, hi = [(0, .16), (.16, 1), (1, float('inf'))][phase]
        valid = np.flatnonzero((trajectory.time[:-1] >= lo) & (trajectory.time[:-1] < hi))
        # Tiny synthetic/debug sequences need not contain all three phases.
        i = int(self.rng.choice(valid)) if len(valid) else int(self.rng.integers(last))
        remaining = last - i
        short = [lag for lag in [1, 2, 4, 8] if lag <= remaining]
        if mode < .70 or remaining <= 8:
            lag = int(self.rng.choice(short))
        else:
            lag = min(remaining, int(np.exp(self.rng.uniform(np.log(9), np.log(remaining + 1)))))
        return trajectory, i, i + lag


def impact_pairs(trajectory, lead_steps=4):
    """Eight fixed pairs around high-drop impact, used only for adapter debugging."""
    if lead_steps < 1:
        raise ValueError('Debug lead must be positive')
    pairs = [(i, i + lead_steps) for i in range(3, 11)]
    if len(trajectory.time) <= pairs[-1][1]:
        raise ValueError('Impact debug fixture does not contain the requested transitions')
    return [(trajectory, i, j) for i, j in pairs]
