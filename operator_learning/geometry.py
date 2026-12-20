"""Reference or current physical coordinates, with explicit radius neighborhoods."""
from collections import OrderedDict
import hashlib

import torch

from official import modules

CENTER = [0.16, 0.08, 0.16]
LENGTH = 0.32


def normalize(coordinates):
    return (coordinates - coordinates.new_tensor(CENTER)) / LENGTH


def radius_graph(data, queries, radius):
    # Explicit chunked search has no backend-dependent degree cap. The caller
    # supplies graphs for these exact coordinates, bypassing a shape-only cache.
    search = modules()['layers.utils.neighbor_search'].NeighborSearch(method='chunked', chunk_size=512)
    return search(data, queries, radius)


def graph_statistics(graph):
    degree = graph['neighbors_row_splits'].diff()
    return {'edges': int(degree.sum()), 'min_degree': int(degree.min()),
            'median_degree': float(degree.float().median()), 'max_degree': int(degree.max())}


class GeometryCache:
    """Small CPU cache keyed by actual coordinates, never just a tensor shape.

    Repeated teacher states can share geometry across temporal pairs. Predicted
    rollout states generally miss the cache and rebuild their own neighborhoods.
    CPU storage keeps cached graphs out of the 8 GiB GPU budget.
    """
    def __init__(self, capacity=64):
        self.capacity = capacity
        self.entries = OrderedDict()

    def get(self, coordinates, latent, radius):
        key = None
        if self.capacity:
            values = coordinates.detach().cpu().numpy().tobytes() + latent.detach().cpu().numpy().tobytes()
            key = (hashlib.sha256(values).digest(), tuple(coordinates.shape), tuple(latent.shape),
                   coordinates.dtype, latent.dtype, radius)
            if key in self.entries:
                self.entries.move_to_end(key)
                return [{k: v.to(coordinates.device) for k, v in graph.items()}
                        for graph in self.entries[key]]
        encoder = radius_graph(coordinates, latent, radius)
        decoder = radius_graph(latent, coordinates, radius)
        if (decoder['neighbors_row_splits'].diff() == 0).any():
            raise FloatingPointError('Source-state particles have left the latent grid support')
        if self.capacity:
            # Evaluation can populate this cache under inference_mode. Its tensors
            # cannot later be saved by autograd's indexing operations. Store normal
            # CPU copies even then; .to('cpu') alone is a no-op for CPU tensors.
            with torch.inference_mode(False):
                self.entries[key] = [{k: v.detach().cpu().clone() for k, v in graph.items()}
                                     for graph in [encoder, decoder]]
            if len(self.entries) > self.capacity:
                self.entries.popitem(last=False)
        return [encoder, decoder]


def build_geometry(reference, config, device):
    q = normalize(torch.as_tensor(reference.copy(), dtype=torch.float32, device=device))
    axes = [torch.linspace(0, size, count, device=device)
            for size, count in zip(config.get('latent_extent_m', [.32, .16, .32]), config['latent_grid'])]
    latent = normalize(torch.stack(torch.meshgrid(*axes, indexing='ij'), dim=-1).reshape(-1, 3))
    radius = config['radius_m'] / LENGTH
    encoder = radius_graph(q, latent, radius)
    decoder = radius_graph(latent, q, radius)
    statistics = {name: graph_statistics(graph) for name, graph in [('encoder', encoder), ('decoder', decoder)]}
    allow_air = config.get('coordinate_mode', 'reference') == 'current'
    if statistics['decoder']['min_degree'] == 0 or (not allow_air and statistics['encoder']['min_degree'] == 0):
        raise ValueError(f'Graph radius leaves queries without neighbors: {statistics}')
    return q, latent, encoder, decoder, statistics
