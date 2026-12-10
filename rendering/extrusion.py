"""Temporary planar-to-spatial adapter. No experiment or reconstruction dependencies."""
from dataclasses import dataclass
import math
import numpy as np


@dataclass(frozen=True)
class Extrusion:
    positions: np.ndarray
    layer_count: int
    layer_spacing_m: float
    requested_depth_m: float
    actual_depth_m: float


def extrude(positions, *, layer_spacing_m: float, depth_m: float) -> Extrusion:
    """Copy XY particles to cell-centred Z layers, centered on Z=0.

    Output order is layer-major, preserving original particle order per layer.
    Round depth up to whole cells; actual_depth is represented cell depth, not
    the distance between the outermost particle centres or reconstructed faces.
    """
    xy = np.asarray(positions, dtype=float)
    if xy.ndim != 2 or xy.shape[1] != 2 or not len(xy) or not np.isfinite(xy).all():
        raise ValueError('Extrusion requires nonempty finite (N, 2) positions')
    if any(not math.isfinite(v) or v <= 0 for v in (layer_spacing_m, depth_m)):
        raise ValueError('Layer spacing and depth must be finite and positive')
    ratio = depth_m / layer_spacing_m
    if not math.isfinite(ratio):
        raise ValueError('Depth/spacing ratio is not finite')
    layers = max(1, math.ceil(ratio - 1e-12))
    actual_depth = layers * layer_spacing_m
    z = (np.arange(layers) + .5) * layer_spacing_m - actual_depth / 2
    xyz = np.empty((layers * len(xy), 3))
    xyz[:, :2] = np.tile(xy, (layers, 1))
    xyz[:, 2] = np.repeat(z, len(xy))
    return Extrusion(xyz, layers, layer_spacing_m, depth_m, actual_depth)
