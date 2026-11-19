#include "sph_operators.h"
#include "config.h"
#include <algorithm>

namespace apple {
SphOperators::SphOperators(const Config &config, const BoundarySamples &boundaries)
    : area_(config.area()), rest_density_(config.rest_density), kernel_(config.support_radius),
      fluid_grid_(config.support_radius), boundary_grid_(config.support_radius) {
    boundary_grid_.build(boundaries.position);
}

void SphOperators::rebuild(Particles &particles, const BoundarySamples &boundaries) {
    const auto &positions = particles.position;
    const std::size_t particle_count = positions.size();

    // Rebuild the moving-fluid search grid and resize the per-particle caches.
    fluid_grid_.build(positions);
    fluid_neighbors_.resize(particle_count);
    boundary_neighbors_.resize(particle_count);
    fluid_gradients_.resize(particle_count);
    particles.density_ratio.resize(particle_count);
    particles.density_rate.resize(particle_count);
    particles.divergence.resize(particle_count);
    inverse_diagonal_.resize(particle_count);
    gradient_sum_.resize(particle_count);

    // Cache density sums and the local response of density to velocity corrections.
    for (std::size_t i = 0; i < particle_count; ++i) {
        fluid_neighbors_[i] = fluid_grid_.query(positions[i], positions);
        boundary_neighbors_[i] = boundary_grid_.query(positions[i], boundaries.position);
        auto &gradients = fluid_gradients_[i];
        gradients.clear();
        double density_ratio = 0.0, fluid_gradient_squared_sum = 0.0;
        Vec2 total_gradient = Vec2::Zero();

        // Fluid samples contribute to density and to both terms of the projection diagonal.
        for (auto j : fluid_neighbors_[i]) {
            density_ratio += area_ * kernel_.value((positions[i] - positions[j]).norm());
            if (i == j)
                continue;
            const Vec2 gradient = area_ * kernel_.gradient(positions[i] - positions[j]);
            gradients.push_back({j, gradient});
            total_gradient += gradient;
            fluid_gradient_squared_sum += gradient.squaredNorm();
        }

        // Akinci V_b is an area in 2D: V_b*W is dimensionless density support.
        // Stationary samples affect the fluid gradient but have no velocity unknowns.
        for (auto b : boundary_neighbors_[i]) {
            density_ratio +=
                boundaries.volume[b] * kernel_.value((positions[i] - boundaries.position[b]).norm());
            total_gradient +=
                boundaries.volume[b] * kernel_.gradient(positions[i] - boundaries.position[b]);
        }

        // Store the rest-density-normalized estimate and guard singular neighborhoods.
        particles.density_ratio[i] = density_ratio;
        gradient_sum_[i] = total_gradient;
        // BK15 Eq. 8 in rest-volume form. Fixed boundaries have no velocity DOFs,
        // so they enter the sum gradient but NOT neighbor_squared_sum.
        // Equivalently D_i = |J_i|²: J_ii=G_i, J_ij=-g_ij for fluid j != i.
        const double diagonal = total_gradient.squaredNorm() + fluid_gradient_squared_sum;
        // BK15 Sec. 3.2 clamps the mass-form denominator Q at 1e-6.
        // In our SI per-unit-depth convention Q=rho0² D [kg²/m^8].
        // Floor D at epsilon_Q/rho0², rather than disabling sparse particles.
        constexpr double mass_denominator_floor = 1e-6;
        inverse_diagonal_[i] =
            1.0 / std::max(diagonal, mass_denominator_floor / (rest_density_ * rest_density_));
    }

    // Positions changed, so refresh the velocity-dependent diagnostic fields as well.
    update_rates(particles);
}

/**
 * @brief Evaluate the continuity equation with stationary wall velocities.
 */
void SphOperators::update_rates(Particles &particles) const {
    const auto &velocities = particles.velocity;
    for (std::size_t i = 0; i < velocities.size(); ++i) {
        // Includes stationary boundary terms because gradient_sum includes walls.
        // With J_ii=G_i and J_ij=-g_ij, this is d_i=(J v)_i. There is no
        // -v_b dot (V_b grad W_ib) term because this component assumes v_b=0.
        double normalized_density_rate = velocities[i].dot(gradient_sum_[i]);
        for (const auto &neighbor_gradient : fluid_gradients_[i])
            normalized_density_rate -=
                velocities[neighbor_gradient.index].dot(neighbor_gradient.value);
        particles.density_rate[i] = normalized_density_rate; // (D rho / Dt) / rho_0 [1/s]
        particles.divergence[i] =
            -normalized_density_rate / std::max(particles.density_ratio[i], 1e-12);
    }
}

void SphOperators::apply_pressure(Particles &particles,
                                  const std::vector<double> &coefficients) const {
    for (std::size_t i = 0; i < particles.velocity.size(); ++i) {
        // Own constraint: G_i includes both fluid and Akinci boundary gradients.
        // Its boundary part is -c_i sum_b V_b grad W_ib (no boundary coefficient).
        Vec2 correction = coefficients[i] * gradient_sum_[i];
        // Neighbor fluid constraints supply the symmetric counterpart. Frozen
        // boundary samples have no independent constraint/pressure unknown here.
        for (const auto &g : fluid_gradients_[i])
            correction += coefficients[g.index] * g.value;
        particles.velocity[i] -= correction;
    }
}
} // namespace apple
