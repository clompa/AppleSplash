#include "particle_removal.h"
#include <stdexcept>

namespace apple {
template <int D>
ParticleRemoval<D> find_particle_removal(const Particles<D> &particles,
    const ParticleRemovalSettings<D> &settings, double mass, const Vec<D> &gravity,
    const Vec<D> &potential_origin) {
    ParticleRemoval<D> result;
    if (!settings.enabled)
        return result;

    // Ascending old indices give a deterministic, safe in-place compaction map.
    result.survivors.reserve(particles.position.size());
    for (std::size_t i = 0; i < particles.position.size(); ++i) {
        const auto &x = particles.position[i];
        const auto &v = particles.velocity[i];
        if (!x.allFinite() || !v.allFinite())
            throw std::runtime_error("Non-finite particle state before removal");
        if (settings.bounds.contains(x)) {
            result.survivors.push_back(i);
            continue;
        }

        // Capture outgoing quantities BEFORE changing arrays. Potential energy
        // can be negative below the tank; do not turn it into a positive loss.
        const double kinetic = 0.5 * mass * v.squaredNorm();
        const double potential = -mass * gravity.dot(x - potential_origin);
        result.events.push_back({particles.id.at(i), x, v, mass, kinetic, potential});
        ++result.totals.count;
        result.totals.mass += mass;
        result.totals.kinetic_energy += kinetic;
        result.totals.potential_energy += potential;
        result.totals.momentum += mass * v;
        result.totals.angular_momentum += cross(x, Vec<D>(mass * v));
    }
    return result;
}

template ParticleRemoval<2> find_particle_removal(const Particles<2> &,
    const ParticleRemovalSettings<2> &, double, const Vec2 &, const Vec2 &);
template ParticleRemoval<3> find_particle_removal(const Particles<3> &,
    const ParticleRemovalSettings<3> &, double, const Vec3 &, const Vec3 &);
} // namespace apple
