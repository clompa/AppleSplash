#include "boundaries.h"
#include "config.h"
#include <algorithm>
#include <cmath>

namespace apple {
TankBoundaries::TankBoundaries(const Config &config)
    : tank_(config.tank), spacing_(config.spacing), mass_(config.mass()) {
    // Lattice centers lie half a spacing outside the walls. Fill corners once.
    const double spacing = config.spacing;
    const int layers = static_cast<int>(std::ceil(config.support_radius / spacing));
    const int tank_columns =
        static_cast<int>(std::ceil((config.tank.max.x() - config.tank.min.x()) / spacing));
    const int tank_rows =
        static_cast<int>(std::ceil((config.tank.max.y() - config.tank.min.y()) / spacing));

    // Extend the bottom below the fluid and across both lower corners.
    for (int y = -layers; y < 0; ++y)
        for (int x = -layers; x < tank_columns + layers; ++x)
            samples_.position.push_back(config.tank.min + spacing * Vec2(x + 0.5, y + 0.5));

    // Add the left and right sides; no samples close the top.
    for (int y = 0; y < tank_rows; ++y)
        for (int layer = 0; layer < layers; ++layer) {
            const double row_height = config.tank.min.y() + spacing * (y + 0.5);
            samples_.position.emplace_back(config.tank.min.x() - spacing * (layer + 0.5),
                                           row_height);
            samples_.position.emplace_back(config.tank.max.x() + spacing * (layer + 0.5),
                                           row_height);
        }

    // Multilayer regular lattice quadrature, NOT Akinci surface-volume weights.
    // Applying surface normalization to a thick lattice overfills wall support.
    samples_.area.assign(samples_.position.size(), config.area());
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
