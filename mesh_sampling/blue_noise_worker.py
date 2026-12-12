"""Isolated seeding adapter for the verified Linux libigl 2.6.3 Python binding."""
import ctypes
from importlib.metadata import version
from pathlib import Path
import sys
import igl
import numpy as np


def main():
    """Set std::rand's seed in this child only; libigl still does all sampling.

    libigl's wrapper lacks a seed argument. Its generate_default_urbg creates an
    mt19937 from std::rand(). On this verified Linux wheel, libc srand controls
    that seed. Fail on unverified environments instead of ignoring the seed.
    """
    if not sys.platform.startswith('linux') or version('libigl') != '2.6.3':
        raise RuntimeError('Seeded blue-noise adapter requires the verified Linux libigl 2.6.3 wheel')
    source, destination, seed, spacing = sys.argv[1:]
    with np.load(Path(source), allow_pickle=False) as arrays:
        vertices, faces = arrays['vertices'], arrays['faces']
    runtime = ctypes.CDLL(None)
    runtime.srand.argtypes = [ctypes.c_uint]
    runtime.srand.restype = None
    runtime.srand(int(seed))
    barycentric, face_ids, positions = igl.blue_noise(vertices, faces, float(spacing))
    np.savez(destination, positions=positions, face_ids=face_ids, barycentric=barycentric)


if __name__ == '__main__':
    main()
