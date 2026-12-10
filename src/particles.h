#pragma once
#include "types.h"

namespace apple {
/**
 * @brief Fluid samples and derived SPH fields in D dimensions, indexed by stable particle ID.
 * Density is stored as rho/rho0; density_rate is (D rho/Dt)/rho0 [1/s].
 */
template <int D> struct Particles {
    Positions<D> position, velocity;
    std::vector<double> density_ratio, density_rate, divergence;
    // Array index is a stable particle ID; particles are never sorted or deleted.
};

/** Total kinetic energy [J] for equal particle masses. */
template <int D> double kinetic_energy(const Particles<D> &particles, double mass) {
    double energy = 0.0;
    for (const auto &v : particles.velocity)
        energy += 0.5 * mass * v.squaredNorm();
    return energy;
}
} // namespace apple
