#include "boundaries.h"
#include "boundary_sampling.h"
#include "boundary_volume.h"
#include "config.h"
#include <algorithm>
#include <cmath>

namespace apple {
TankBoundaries::TankBoundaries(const Config &config)
    : tank_(config.tank), spacing_(config.spacing), mass_(config.mass()) {
    // The tank is one static body anchored at the physical lower-left corner.
    bodies_.push_back({config.tank.min, 0.0, BodyMotion::Static});
    // Sample in the body's local frame, then derive the stationary world state.
    samples_.local_position = sample_tank_surface(config.tank.max - config.tank.min,
                                                 config.boundary_spacing,
                                                 config.boundary_offset());
    samples_.position.reserve(samples_.local_position.size());
    for (const auto &local : samples_.local_position)
        samples_.position.push_back(bodies_[0].position + local);
    samples_.velocity.assign(samples_.position.size(), Vec2::Zero());
    samples_.body_id.assign(samples_.position.size(), 0);

    // Akinci Eq. 4 uses only boundary neighbors, with the same kernel as the fluid.
    // The tank never moves, so compute once; no normalization inside DFSPH loops.
    samples_.volume = compute_boundary_volumes(samples_.position,
                                              CubicSpline2D(config.support_radius));
}

void TankBoundaries::reset_contacts(std::size_t particle_count) {
    wall_side_.assign(particle_count, {1, 1, -1});
}

void TankBoundaries::constrain_velocity(Particles &particles, double dt, bool before_advection,
                                        StepStats &stats) {
    // Explicit frictionless, zero-restitution contact. Boundary SPH support alone
    // cannot prevent an under-dense free-surface particle from entering a wall.
    // Constrain velocities, never clip positions after integration.
    for (std::size_t i = 0; i < particles.position.size(); ++i) {
        const Vec2 &position = particles.position[i];
        Vec2 &velocity = particles.velocity[i];
        const Vec2 velocity_before = velocity;
        const double contact_tolerance = 1e-10 * spacing_;

        // Keep the approach side across roundoff at contact and legitimate spills over the rim.
        auto constrain_segment = [&](int wall_id, int axis, double wall_coordinate,
                                     double segment_min, double segment_max) {
            const double distance = position[axis] - wall_coordinate;
            if (std::abs(distance) > contact_tolerance)
                wall_side_[i][wall_id] = distance > 0.0 ? 1 : -1;
            const int side = wall_side_[i][wall_id];

            // Before moving particles, cap the normal component at the swept contact location.
            if (before_advection) {
                if (side * velocity[axis] >= 0.0)
                    return;
                if (std::abs(distance) <= contact_tolerance &&
                    position[1 - axis] >= segment_min - contact_tolerance &&
                    position[1 - axis] <= segment_max + contact_tolerance) {
                    velocity[axis] = 0.0;
                    return;
                }
                const double hit_time = -distance / velocity[axis];
                if (hit_time < 0.0 || hit_time > dt)
                    return;
                const double tangential_position =
                    position[1 - axis] + std::max(hit_time, 0.0) * velocity[1 - axis];
                if (tangential_position >= segment_min - contact_tolerance &&
                    tangential_position <= segment_max + contact_tolerance)
                    velocity[axis] = -distance / dt;

            } else if (std::abs(distance) <= contact_tolerance &&
                       position[1 - axis] >= segment_min - contact_tolerance &&
                       position[1 - axis] <= segment_max + contact_tolerance &&
                       side * velocity[axis] < 0.0) {
                // After advection, suppress inward velocity only at existing contacts.
                velocity[axis] = 0.0;
            }
        };
        // Two passes account for a tangential change from the other wall at corners.
        for (int pass = 0; pass < 2; ++pass) {
            constrain_segment(0, 1, tank_.min.y(), tank_.min.x(), tank_.max.x());
            constrain_segment(1, 0, tank_.min.x(), tank_.min.y(), tank_.max.y());
            constrain_segment(2, 0, tank_.max.x(), tank_.min.y(), tank_.max.y());
        }

        // Log only the velocity change caused by this explicit wall constraint.
        if ((velocity - velocity_before).squaredNorm() > 0.0) {
            ++stats.wall_contacts;
            stats.contact_kinetic_change +=
                0.5 * mass_ * (velocity.squaredNorm() - velocity_before.squaredNorm());
            stats.contact_impulse += mass_ * (velocity - velocity_before);
        }
    }
}

void TankBoundaries::check_crossing(std::size_t i, const Vec2 &previous, const Vec2 &next,
                                    StepStats &stats) const {
    auto check_crossing = [&](int id, int axis, double wall, double lo, double hi) {
        const double previous_distance = previous[axis] - wall, next_distance = next[axis] - wall;
        const double eps = 1e-10 * spacing_;
        if (std::abs(previous_distance) <= eps) {
            if (wall_side_[i][id] * next_distance >= -eps)
                return;
        } else if (previous_distance * next_distance >= 0.0 || std::abs(next_distance) <= eps) {
            return;
        }
        const double crossing_fraction =
            std::clamp(-previous_distance / (next_distance - previous_distance), 0.0, 1.0);
        const double crossing_coordinate =
            previous[1 - axis] + crossing_fraction * (next[1 - axis] - previous[1 - axis]);
        if (crossing_coordinate >= lo && crossing_coordinate <= hi)
            stats.wall_crossing_depth =
                std::max(stats.wall_crossing_depth, std::abs(next_distance));
    };
    check_crossing(0, 1, tank_.min.y(), tank_.min.x(), tank_.max.x());
    check_crossing(1, 0, tank_.min.x(), tank_.min.y(), tank_.max.y());
    check_crossing(2, 0, tank_.max.x(), tank_.min.y(), tank_.max.y());
}
} // namespace apple
