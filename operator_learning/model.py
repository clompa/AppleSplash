"""Official GAOT plus our readable joint fluid/rigid-state interface.

All states returned here are physical. Only the features and predicted residuals
are normalized. No true future geometry/body state is used during prediction.
"""
import math
from types import SimpleNamespace

import torch
from torch import nn

from data import State
from geometry import GeometryCache, build_geometry, normalize
from official import modules


class WaterSphereGAOT(nn.Module):
    def __init__(self, reference, statistics, config, device='cpu'):
        super().__init__()
        if len(config['latent_grid']) != 3 or any(n < 2 or n % 2 for n in config['latent_grid']):
            raise ValueError('The 3D latent grid needs three positive even dimensions')
        if config['lifting_channels'] < 3 or config['lifting_channels'] % 3:
            raise ValueError('3D absolute embeddings require lifting_channels to be a multiple of 3')
        if config['transformer_width'] % 4 or config['layers'] < 1:
            raise ValueError('Transformer width must divide into four heads; layers must be positive')
        for key in ['radius_m', 'water_position_loss_scale_m', 'sphere_center_loss_scale_m',
                    'time_scale_s', 'reference_step_s']:
            if key in config and (not math.isfinite(config[key]) or config[key] <= 0):
                raise ValueError(f'{key} must be finite and positive')
        upstream = modules()
        magno = upstream['layers.magno'].MAGNOConfig(
            coord_dim=3, radius=config['radius_m'] / .32,
            lifting_channels=config['lifting_channels'], hidden_size=config['graph_width'],
            mlp_layers=3, scales=[1.0], use_attention=True, use_geoembed=True,
            node_embedding=config.get('node_embedding', False),
            sampling_strategy=None, precompute_edges=True, neighbor_search_method='chunked')
        attention = upstream['layers.attn'].AttentionConfig(num_heads=4, num_kv_heads=4,
                                                           use_conditional_norm=False)
        transformer = upstream['layers.attn'].TransformerConfig(
            patch_size=2, hidden_size=config['transformer_width'], num_layers=config['layers'],
            positional_embedding='absolute', attn_config=attention)
        settings = SimpleNamespace(latent_tokens_size=config['latent_grid'],
                                   args=SimpleNamespace(magno=magno, transformer=transformer))
        self.backbone = upstream['gaot'].GAOT(input_size=24, output_size=19, config=settings)
        # A residual model should initially predict persistence, rather than an
        # arbitrary displacement/rotation. This changes initialization only; the
        # official encoder/processor/decoder architecture remains untouched.
        head = self.backbone.decoder.projection.fcs[-1]
        nn.init.zeros_(head.weight)
        nn.init.zeros_(head.bias)
        # Optional, explicitly labeled adapter ablation. The coarse latent grid
        # can lose point-scale velocity information. A small shared pointwise
        # term lets the water update also read its own current state directly.
        # It is off in the pure-GAOT baseline and never replaces the backbone.
        local_width = config.get('local_water_readout_channels', 0)
        self.local_water_readout = None
        if local_width:
            self.local_water_readout = nn.Sequential(nn.Linear(27, local_width), nn.SiLU(), nn.Linear(local_width, 6))
            nn.init.zeros_(self.local_water_readout[-1].weight)
            nn.init.zeros_(self.local_water_readout[-1].bias)
        q, latent, encoder, decoder, self.graph_statistics = build_geometry(reference, config, device)
        # Geometry is reconstructed for each reference cloud, not stored as learned
        # checkpoint weights. register_buffer keeps .to(device) behavior correct.
        self.register_buffer('q', q, persistent=False)
        self.register_buffer('reference_physical', torch.as_tensor(reference.copy(), dtype=torch.float32), persistent=False)
        self.register_buffer('latent', latent, persistent=False)
        self.coordinate_mode = config.get('coordinate_mode', 'reference')
        if self.coordinate_mode not in ['reference', 'current']:
            raise ValueError('Unknown coordinate mode')
        self.radius = config['radius_m'] / .32
        self.geometry_cache = GeometryCache(config.get('geometry_cache_size', 64))
        for name, graph in [('encoder', encoder), ('decoder', decoder)]:
            self.register_buffer(name + '_index', graph['neighbors_index'], persistent=False)
            self.register_buffer(name + '_splits', graph['neighbors_row_splits'], persistent=False)
        self.register_buffer('mean', torch.tensor(statistics['mean'], dtype=torch.float32))
        self.register_buffer('scale', torch.tensor(statistics['scale'], dtype=torch.float32))
        self.rotation_scale = statistics['rotation_scale']
        # Input statistics describe the data distribution. Position losses instead
        # use isotropic physical scales: per-axis variance otherwise makes a
        # vertical sphere error much cheaper than the same horizontal error.
        self.water_position_scale = config.get('water_position_loss_scale_m', .32 / 28 / 4)
        self.sphere_position_scale = config.get('sphere_center_loss_scale_m', .01)
        self.horizon = config.get('time_scale_s', 4.0)
        self.stepper = config.get('stepper', 'residual')
        self.reference_step = config.get('reference_step_s', .02)
        if self.stepper not in ['residual', 'secant']:
            raise ValueError('Unknown stepper: choose residual or secant')
        self.to(device)

    def graph(self, name):
        return [{'neighbors_index': getattr(self, name + '_index'),
                 'neighbors_row_splits': getattr(self, name + '_splits')}]

    def forward(self, current, start_time, lead_time, initial_center):
        if lead_time <= 0:
            raise ValueError('Prediction lead time must be positive')
        batch, points, _ = current.water.shape
        water = (current.water - self.mean[:6]) / self.scale[:6]
        sphere = (current.sphere - self.mean[6:]) / self.scale[6:]
        # Times and release conditions are known inputs, never predicted targets.
        time_features = water.new_tensor([start_time / self.horizon, lead_time / self.horizon])
        time_features = time_features.view(1, 1, 2).expand(batch, points, 2)
        release = normalize(initial_center).view(batch, 1, 3).expand(batch, points, 3)
        features = torch.cat([water, sphere[:, None, :].expand(batch, points, 13),
                              time_features, release], dim=-1)
        coordinates = self.q
        encoder, decoder = self.graph('encoder'), self.graph('decoder')
        if self.coordinate_mode == 'current':
            if batch != 1:
                raise ValueError('Current-coordinate mode currently supports batch size one')
            # Geometry comes from the source state. During rollout this state is
            # predicted. Future teacher positions are never decoder queries.
            coordinates = normalize(self.reference_physical + current.water[0, :, :3]).detach()
            if not torch.equal(coordinates, self.q):
                enc, dec = self.geometry_cache.get(coordinates, self.latent, self.radius)
                encoder, decoder = [enc], [dec]
        residual = self.backbone(latent_tokens_coord=self.latent, xcoord=coordinates,
                                 query_coord=coordinates, pndata=features,
                                 encoder_nbrs=encoder, decoder_nbrs=decoder)
        if self.local_water_readout is not None:
            physical = self.reference_physical[None] + current.water[..., :3]
            local = self.local_water_readout(torch.cat([features, normalize(physical)], dim=-1))
            residual = torch.cat([residual[..., :6]+local, residual[..., 6:]], dim=-1)
        if self.stepper == 'secant':
            # GAOT's finite-difference strategy, in increments per saved interval.
            # This is an average rate over the requested lead, not an instantaneous
            # acceleration. Lead-dependent features can still model impact events.
            residual = residual * (lead_time / self.reference_step)
        next_water = current.water + residual[..., :6] * self.scale[:6]
        next_sphere = current.sphere + residual[..., 6:].mean(dim=1) * self.scale[6:]
        quaternion = next_sphere[:, 6:10]
        norm = torch.linalg.vector_norm(quaternion, dim=-1, keepdim=True)
        if (not torch.isfinite(next_water).all() or not torch.isfinite(next_sphere).all()
                or not torch.isfinite(norm).all() or (norm < 1e-6).any()):
            raise FloatingPointError('Non-finite state or degenerate predicted quaternion')
        # Avoid modifying tensors needed by autograd in place.
        next_sphere = torch.cat([next_sphere[:, :6], quaternion / norm, next_sphere[:, 10:]], dim=-1)
        return State(next_water, next_sphere)

    def loss(self, prediction, target, lead_time=None):
        losses = {}
        for name, section in [('displacement', slice(0, 3)), ('water_velocity', slice(3, 6))]:
            scale = self.water_position_scale if name == 'displacement' else self.scale[section]
            losses[name] = (((prediction.water[..., section] - target.water[..., section]) /
                             scale)**2).mean()
        for name, section in [('sphere_center', slice(0, 3)), ('sphere_velocity', slice(3, 6)),
                              ('sphere_omega', slice(10, 13))]:
            scale = self.sphere_position_scale if name == 'sphere_center' else self.scale[6:][section]
            losses[name] = (((prediction.sphere[..., section] - target.sphere[..., section]) / scale)**2).mean()
        q, target_q = prediction.sphere[:, 6:10], target.sphere[:, 6:10]
        chord = torch.minimum(((q - target_q)**2).sum(-1), ((q + target_q)**2).sum(-1))
        losses['sphere_rotation'] = chord.mean() / self.rotation_scale**2
        if self.stepper == 'secant':
            if lead_time is None or lead_time <= 0:
                raise ValueError('Secant loss requires the actual positive lead time')
            # Train rates rather than letting long jumps dominate the gradient.
            # Physical endpoint errors are always reported separately in metrics.
            factor = lead_time / self.reference_step
            losses = {name: value / factor**2 for name, value in losses.items()}
        return sum(losses.values()), losses
