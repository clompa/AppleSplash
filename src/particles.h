#pragma once
#include "types.h"

namespace apple {
/**
 * @brief Compact fluid arrays in D dimensions, with permanent IDs independent of storage.
 * Density is stored as rho/rho0; density_rate is (D rho/Dt)/rho0 [1/s].
 */
template <int D> struct Particles {
    std::vector<std::size_t> id;
    Positions<D> position, velocity;
    std::vector<double> density_ratio, density_rate, divergence;
};

/** Gather an ordered subset in place: survivors[new_index] is the old index.
 * Survivors must be strictly increasing. Copying toward the front preserves
 * unread entries, the relative order of particles, and deterministic summation.
 */
template <class T>
void retain_entries(std::vector<T> &values, const std::vector<std::size_t> &survivors) {
    for (std::size_t i = 0; i < survivors.size(); ++i)
        if (i != survivors[i])
            values.at(i) = values.at(survivors[i]);
    values.resize(survivors.size());
}

/** Apply ONE survivor mapping to every particle field; rebuild neighbor caches afterward. */
template <int D>
void retain_particles(Particles<D> &particles, const std::vector<std::size_t> &survivors) {
    retain_entries(particles.id, survivors);
    retain_entries(particles.position, survivors);
    retain_entries(particles.velocity, survivors);
    retain_entries(particles.density_ratio, survivors);
    retain_entries(particles.density_rate, survivors);
    retain_entries(particles.divergence, survivors);
}

/** Total kinetic energy [J] for equal particle masses. */
template <int D> double kinetic_energy(const Particles<D> &particles, double mass) {
    double energy = 0.0;
    for (const auto &v : particles.velocity)
        energy += 0.5 * mass * v.squaredNorm();
    return energy;
}
} // namespace apple
