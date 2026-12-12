#include "sph_operators.h"
#include "config.h"
#include "parallel.h"
#include <algorithm>

namespace apple {
template <int D>
SphOperators<D>::SphOperators(const Config<D> &config, const BoundarySamples<D> &boundaries)
    : particle_volume_(config.particle_volume()), rest_density_(config.rest_density), mass_(config.mass()),
      kernel_(config.support_radius),
      fluid_grid_(config.support_radius), boundary_grid_(config.support_radius) {
    boundary_grid_.build(boundaries.position);
}

template <int D>
void SphOperators<D>::rebuild(Particles<D> &particles, const BoundarySamples<D> &boundaries) {
    const auto &positions = particles.position;
    const std::size_t particle_count = positions.size();

    // Both geometries may have moved. Rebuild boundary search as well, otherwise
    // samples that changed grid cells would silently disappear from neighborhoods.
    fluid_grid_.build(positions);
    boundary_grid_.build(boundaries.position);
    // Reactions must use the same sample ownership and geometry as the gradients,
    // including when the body moves before the following divergence projection.
    boundary_positions_ = boundaries.position;
    boundary_owners_ = boundaries.body_id;
    refresh_boundary_velocities(boundaries);
    fluid_neighbors_.resize(particle_count);
    boundary_neighbors_.resize(particle_count);
    fluid_gradients_.resize(particle_count);
    boundary_gradients_.resize(particle_count);
    particles.density_ratio.resize(particle_count);
    particles.density_rate.resize(particle_count);
    particles.divergence.resize(particle_count);
    inverse_diagonal_.resize(particle_count);
    constraint_response_.resize(particle_count);
    gradient_sum_.resize(particle_count);

    // Cache density sums and the local response of density to velocity corrections.
    for_each_particle(particle_count, [&](std::size_t i) {
        fluid_neighbors_[i] = fluid_grid_.query(positions[i], positions);
        boundary_neighbors_[i] = boundary_grid_.query(positions[i], boundaries.position);
        auto &gradients = fluid_gradients_[i];
        gradients.clear();
        auto &boundary_gradients = boundary_gradients_[i];
        boundary_gradients.clear();
        double density_ratio = 0.0, fluid_gradient_squared_sum = 0.0;
        Vec<D> total_gradient = Vec<D>::Zero();

        // Fluid samples contribute to density and to both terms of the projection diagonal.
        for (auto j : fluid_neighbors_[i]) {
            density_ratio += particle_volume_ * kernel_.value((positions[i] - positions[j]).norm());
            if (i == j)
                continue;
            const Vec<D> gradient = particle_volume_ * kernel_.gradient(positions[i] - positions[j]);
            gradients.push_back({j, gradient});
            total_gradient += gradient;
            fluid_gradient_squared_sum += gradient.squaredNorm();
        }

        // Akinci V_b [m^D] times W [1/m^D] is dimensionless density support.
        // Prescribed samples affect the fluid gradient but have no velocity unknowns.
        for (auto b : boundary_neighbors_[i]) {
            density_ratio +=
                boundaries.volume[b] * kernel_.value((positions[i] - boundaries.position[b]).norm());
            const Vec<D> gradient = boundaries.volume[b] * kernel_.gradient(positions[i] - boundaries.position[b]);
            boundary_gradients.push_back({b, gradient});
            total_gradient += gradient;
        }

        // Store the rest-density-normalized estimate and guard singular neighborhoods.
        particles.density_ratio[i] = density_ratio;
        gradient_sum_[i] = total_gradient;
        // BK15 Eq. 8 in rest-volume form. Prescribed boundaries have no velocity DOFs,
        // so they enter the sum gradient but NOT neighbor_squared_sum.
        // Equivalently D_i = |J_i|²: J_ii=G_i, J_ij=-g_ij for fluid j != i.
        const double diagonal = total_gradient.squaredNorm() + fluid_gradient_squared_sum;
        // Preserve the actual constraint strength before the numerical floor can
        // hide isolation. R² removes length units, allowing one history threshold
        // across uniformly scaled scenes. This does not change the pressure factor.
        constraint_response_[i] = kernel_.radius() * kernel_.radius() * diagonal;
        // BK15 Sec. 3.2 clamps the mass-form denominator Q at 1e-6.
        // In our SI per-unit-depth convention Q=rho0² D [kg²/m^8].
        // Floor D at epsilon_Q/rho0², rather than disabling sparse particles.
        constexpr double mass_denominator_floor = 1e-6;
        inverse_diagonal_[i] =
            1.0 / std::max(diagonal, mass_denominator_floor / (rest_density_ * rest_density_));
    });

    // Positions changed, so refresh the velocity-dependent diagnostic fields as well.
    update_rates(particles);
}

template <int D>
void SphOperators<D>::refresh_boundary_velocities(const BoundarySamples<D> &boundaries) {
    boundary_velocities_ = boundaries.velocity;
    // "Any component nonzero", for any D (2D: same as v.x() != 0 || v.y() != 0).
    has_boundary_motion_ = std::any_of(boundary_velocities_.begin(), boundary_velocities_.end(),
        [](const Vec<D> &v) { return (v.array() != 0.0).any(); });
}

/**
 * @brief Evaluate continuity with prescribed boundary-relative velocities.
 */
template <int D> void SphOperators<D>::update_rates(Particles<D> &particles) const {
    const auto &velocities = particles.velocity;
    for_each_particle(velocities.size(), [&](std::size_t i) {
        // d_i = sum_j A*(v_i-v_j).grad W_ij
        //     + sum_b V_b*(v_i-v_b).grad W_ib.
        // The v_i part is already in G_i; subtract the prescribed neighbor terms.
        double normalized_density_rate = velocities[i].dot(gradient_sum_[i]);
        for (const auto &neighbor_gradient : fluid_gradients_[i])
            normalized_density_rate -=
                velocities[neighbor_gradient.index].dot(neighbor_gradient.value);
        // Skip the all-static loop to preserve historical signed-zero arithmetic
        // and avoid extra pair work in the common tank-only experiment.
        if (has_boundary_motion_)
            for (const auto &g : boundary_gradients_[i])
                normalized_density_rate -= boundary_velocities_[g.index].dot(g.value);
        particles.density_rate[i] = normalized_density_rate; // (D rho / Dt) / rho_0 [1/s]
        particles.divergence[i] =
            -normalized_density_rate / std::max(particles.density_ratio[i], 1e-12);
    });
}

template <int D>
void SphOperators<D>::apply_xsph(Particles<D> &particles, double epsilon) const {
    // Off by default: skip all arithmetic so disabled runs reproduce old results exactly.
    if (epsilon == 0.0)
        return;
    const auto &positions = particles.position;
    const auto &velocities = particles.velocity;
    const auto &density_ratio = particles.density_ratio;

    // Pass 1: compute every change from the SAME old velocities (Jacobi snapshot).
    // Updating in place would make the result depend on particle order and break
    // the pairwise cancellation that conserves momentum.
    Positions<D> smoothing(velocities.size(), Vec<D>::Zero());
    for_each_particle(velocities.size(), [&](std::size_t i) {
        for (auto j : fluid_neighbors_[i]) {
            if (i == j)
                continue; // v_i - v_i = 0; skip the self term.
            // Neighbour volume A/s with the pair-averaged density ratio: w_ij == w_ji
            // bitwise (same distance, commutative sum), so pair changes cancel exactly.
            const double weight = particle_volume_ * kernel_.value((positions[i] - positions[j]).norm()) /
                                  (0.5 * (density_ratio[i] + density_ratio[j]));
            smoothing[i] += weight * (velocities[j] - velocities[i]);
        }
    });

    // Pass 1 joins before any velocity is changed. Preserve each particle's
    // neighbor order and the same two-pass snapshot with any thread count.
    // Pass 2: apply the fraction epsilon of each change.
    for_each_particle(velocities.size(), [&](std::size_t i) {
        particles.velocity[i] += epsilon * smoothing[i];
    });
}

template <int D>
void SphOperators<D>::apply_pressure(Particles<D> &particles,
                                     const std::vector<double> &coefficients,
                                     PressureReactions<D> *reactions, PressureApplication source) const {
    for_each_particle(particles.velocity.size(), [&](std::size_t i) {
        // Own constraint: G_i includes both fluid and Akinci boundary gradients.
        // Its boundary part is -c_i sum_b V_b grad W_ib (no boundary coefficient).
        Vec<D> correction = coefficients[i] * gradient_sum_[i];
        // Neighbor fluid constraints supply the symmetric counterpart. Frozen
        // boundary samples have no independent constraint/pressure unknown here.
        for (const auto &g : fluid_gradients_[i])
            correction += coefficients[g.index] * g.value;
        particles.velocity[i] -= correction;
    });

    // Retain exact particle/pair accumulation order in the shared body ledgers.
    // This pass reads coefficients and cached geometry only; moving it after the
    // velocity gather preserves the applied impulses without locks or atomics.
    if (!reactions)
        return;
    for (std::size_t i = 0; i < particles.velocity.size(); ++i) {
        // For this SAME applied coefficient, the boundary share of fluid motion is
        // delta_v_i,b = -c_i * V_b * grad W_ib. Deliver -m_i*delta_v_i,b to its body
        // at x_b. Fluid-fluid pressure shares have no rigid-body counterpart.
        // Do not recompute a second pressure force or multiply by dt again.
        if (coefficients[i] != 0.0)
            for (const auto &g : boundary_gradients_[i]) {
                const Vec<D> body_impulse = mass_ * coefficients[i] * g.value;
                reactions->add(boundary_owners_[g.index], boundary_positions_[g.index],
                               body_impulse, source);
            }
    }
}

// Explicit instantiation for both dimensions.
template class SphOperators<2>;
template class SphOperators<3>;
} // namespace apple
