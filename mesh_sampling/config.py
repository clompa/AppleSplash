"""Strict preparation requests; lengths are metres after explicit source scaling."""
from dataclasses import dataclass
import json
from pathlib import Path
import numpy as np


def read_json(path):
    """Reject duplicate keys and nonstandard NaN/Infinity JSON constants."""
    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError(f'Duplicate JSON key: {key}')
            result[key] = value
        return result

    def invalid(value):
        raise ValueError(f'Nonfinite JSON constant: {value}')

    return json.loads(Path(path).read_text(), object_pairs_hook=pairs,
                      parse_constant=invalid)


@dataclass(frozen=True)
class Request:
    source: Path
    settings: dict

    @classmethod
    def load(cls, path):
        """Resolve source paths relative to the request, never the caller's cwd."""
        path = Path(path).resolve()
        data = read_json(path)
        expected = {'request_version', 'source_mesh', 'source_unit_m',
                    'source_to_y_up_rotation', 'target_spacing_m', 'inward_offset_m', 'seed'}
        if (not isinstance(data, dict) or not expected.issubset(data) or
                set(data) - expected - {'offset', 'sampling'}):
            raise ValueError(f'Request requires {sorted(expected)}; optional blocks: offset, sampling')
        if type(data['request_version']) is not int or data['request_version'] != 1:
            raise ValueError('request_version must be integer 1')

        # A bool is a Python number but is not a meaningful physical length.
        for name in ('source_unit_m', 'target_spacing_m', 'inward_offset_m'):
            value = data[name]
            if type(value) not in (int, float) or not np.isfinite(value) or value <= 0:
                raise ValueError(f'{name} must be finite and positive')
            data[name] = float(value)
        if type(data['seed']) is not int or not 0 <= data['seed'] <= 2**32 - 1:
            raise ValueError('seed must be an integer in [0, 4294967295]')

        # Inspection requests remain valid without inset settings. The inset CLI
        # requires this explicit block instead of choosing an accuracy silently.
        if 'offset' in data:
            block = data['offset']
            required = {'grid_resolution', 'error_tolerance_m'}
            if (not isinstance(block, dict) or not required.issubset(block) or
                    set(block) - required - {'probe_count', 'allow_topology_change'}):
                raise ValueError('offset needs grid_resolution, error_tolerance_m; '
                                 'optional probe_count, allow_topology_change')
            n = block['grid_resolution']
            if type(n) is not int or not 8 <= n <= 160:
                raise ValueError('offset.grid_resolution must be an integer in [8, 160]')
            error = block['error_tolerance_m']
            if (type(error) not in (int, float) or not np.isfinite(error) or
                    not 0 < error < data['inward_offset_m']):
                raise ValueError('offset.error_tolerance_m must be positive and smaller than the inset')
            block['error_tolerance_m'] = float(error)
            block.setdefault('probe_count', 4096)
            if type(block['probe_count']) is not int or not 64 <= block['probe_count'] <= 100000:
                raise ValueError('offset.probe_count must be an integer in [64, 100000]')
            if ('allow_topology_change' in block and
                    type(block['allow_topology_change']) is not bool):
                raise ValueError('offset.allow_topology_change must be a boolean')

        # Coverage is an explicit acceptance distance, distinct from pair separation.
        if 'sampling' in data:
            block = data['sampling']
            if (not isinstance(block, dict) or 'coverage_tolerance_m' not in block or
                    set(block) - {'coverage_tolerance_m', 'probe_count'}):
                raise ValueError('sampling needs coverage_tolerance_m; optional probe_count')
            tolerance = block['coverage_tolerance_m']
            if type(tolerance) not in (int, float) or not np.isfinite(tolerance) or tolerance <= 0:
                raise ValueError('sampling.coverage_tolerance_m must be finite and positive')
            block['coverage_tolerance_m'] = float(tolerance)
            block.setdefault('probe_count', 4096)
            if type(block['probe_count']) is not int or not 64 <= block['probe_count'] <= 100000:
                raise ValueError('sampling.probe_count must be an integer in [64, 100000]')

        # Q maps column vectors into y-up coordinates and must preserve handedness.
        raw = data['source_to_y_up_rotation']
        if (not isinstance(raw, list) or len(raw) != 3 or
                any(not isinstance(row, list) or len(row) != 3 for row in raw) or
                any(type(x) not in (int, float) for row in raw for x in row)):
            raise ValueError('source_to_y_up_rotation must be a numeric 3 by 3 matrix')
        rotation = np.asarray(raw, dtype=float)
        if (not np.isfinite(rotation).all() or
                not np.allclose(rotation.T @ rotation, np.eye(3), atol=1e-10, rtol=0) or
                not np.isclose(np.linalg.det(rotation), 1, atol=1e-10, rtol=0)):
            raise ValueError('source_to_y_up_rotation must be a proper rotation (determinant +1)')
        data['source_to_y_up_rotation'] = rotation.tolist()
        if not isinstance(data['source_mesh'], str) or not data['source_mesh']:
            raise ValueError('source_mesh must be a nonempty path string')
        source = (path.parent / data['source_mesh']).resolve()
        if source.suffix.lower() != '.obj' or not source.is_file():
            raise ValueError(f'Expected an existing triangle OBJ: {source}')
        return cls(source, data)
