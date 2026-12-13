#pragma once
#include "particles.h"

namespace apple {
/** Optional fluid-only cutoff in world metres. It exerts no collision force. */
template <int D> struct ParticleRemovalSettings {
    bool enabled = false;
    Box<D> bounds;
};

/** Signed outgoing quantities, measured at deletion. Angular momentum is about
 * the world origin; potential energy uses the same reference as the simulation.
 */
template <int D> struct RemovalTotals {
    std::size_t count = 0;
    double mass = 0.0, kinetic_energy = 0.0, potential_energy = 0.0;
    Vec<D> momentum = Vec<D>::Zero();
    Angular<D> angular_momentum = zero_angular<D>();

    void add(const RemovalTotals &other) {
        count += other.count;
        mass += other.mass;
        kinetic_energy += other.kinetic_energy;
        potential_energy += other.potential_energy;
        momentum += other.momentum;
        angular_momentum += other.angular_momentum;
    }
};

/** Final state of one removed particle, retained only until this step is recorded. */
template <int D> struct RemovedParticle {
    std::size_t id;
    Vec<D> position, velocity;
    double mass, kinetic_energy, potential_energy;
};

/** Selection result. The same survivor indices must remap state and histories.
 * No removal means an empty event list and no remapping/rebuild is necessary.
 */
template <int D> struct ParticleRemoval {
    std::vector<std::size_t> survivors;
    std::vector<RemovedParticle<D>> events;
    RemovalTotals<D> totals;
};

/** Classify a completed fluid state without changing it. Box faces are inclusive.
 * Non-finite state is an error, never a particle eligible for silent removal.
 */
template <int D>
ParticleRemoval<D> find_particle_removal(const Particles<D> &particles,
    const ParticleRemovalSettings<D> &settings, double mass, const Vec<D> &gravity,
    const Vec<D> &potential_origin);
} // namespace apple
