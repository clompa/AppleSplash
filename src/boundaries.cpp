#include "boundaries.h"
#include "bullet_rigid_world.h"
#include "boundary_sampling.h"
#include "boundary_volume.h"
#include "config.h"
#include "rigid_geometry.h"
#include "rigid_mass.h"
#include <algorithm>
#include <cmath>

namespace apple {
SceneBoundaries::SceneBoundaries(const Config<2> &config)
    : support_radius_(config.support_radius) {
    // The tank is one static body anchored at the physical lower-left corner.
    RigidBody2D tank;
    tank.position = config.tank.min;
    append_body(tank, sample_tank_surface(config.tank.max - config.tank.min,
                                         config.boundary_spacing, config.boundary_offset()));

    // Both analytic shapes use their physical center as local origin. Geometry
    // selects samples; the SPH operators do not branch on shape or corner type.
    for (const auto &object : config.objects) {
        RigidBody2D body;
        body.id = object.id;
        body.shape = object.shape;
        body.motion = object.motion;
        body.position = object.position;
        body.angle = object.angle;
        body.radius = object.radius;
        body.size = object.size;
        body.linear_velocity = object.linear_velocity;
        body.angular_velocity = object.angular_velocity;
        const auto properties = mass_properties(object, config.slice_depth);
        body.mass = properties.mass;
        body.inertia = properties.inertia;
        // Sampling is shape-specific; all subsequent motion and SPH work is shared.
        append_body(body, object.shape == BodyShape::Circle ?
            sample_circle_surface(object.radius, config.boundary_spacing, config.boundary_offset()) :
            sample_rectangle_surface(object.size, config.boundary_spacing, config.boundary_offset()));
    }

    // Akinci Eq. 4 uses only boundary neighbors, with the same kernel as the fluid.
    // Nearby bodies participate together, including both edges at every corner.
    initial_bodies_ = bodies_;
    rigid_world_ = std::make_unique<BulletRigidWorld>(config, bodies_);
    synchronize_samples();
    samples_.volume = compute_boundary_volumes(samples_.position,
                                              CubicSpline2D(config.support_radius));
}

void SceneBoundaries::append_body(const RigidBody2D &body, const Positions2 &local_positions) {
    const std::size_t id = bodies_.size();
    bodies_.push_back(body);

    // Apply x_world = center + R(angle)*x_local. Keep the unrotated tank path
    // identical to its original arithmetic for tank-only regression comparisons.
    for (const auto &local : local_positions) {
        samples_.local_position.push_back(local);
        samples_.position.push_back(body.position + rotate(local, body.angle));
        samples_.velocity.push_back(Vec2::Zero());
        samples_.body_id.push_back(id);
    }
}

void SceneBoundaries::synchronize_samples() {
    // Rigid kinematics: v_b = V + omega*(-r_y, r_x), with r in WORLD coordinates.
    for (std::size_t b = 0; b < samples_.position.size(); ++b) {
        const auto &body = bodies_[samples_.body_id[b]];
        const Vec2 lever = rotate(samples_.local_position[b], body.angle);
        samples_.position[b] = body.position + lever;
        samples_.velocity[b] = body.linear_velocity +
                              body.angular_velocity * Vec2(-lever.y(), lever.x());
    }
}

SceneBoundaries::~SceneBoundaries() = default;

/** Recompute combined Akinci V_b when relative boundary geometry changes. */
void SceneBoundaries::normalize_samples() {
    synchronize_samples();
    samples_.volume = compute_boundary_volumes(samples_.position, CubicSpline2D(support_radius_));
}

void SceneBoundaries::set_time(double time) {
    bool moving = false;
    // The divergence projection sees the prescribed END pose, as before. Bullet
    // itself receives this trajectory during its later solid step. Dynamic poses
    // remain frozen until all fluid pressure reactions have been accumulated.
    for (std::size_t id = 1; id < bodies_.size(); ++id) {
        const auto &initial = initial_bodies_[id];
        if (initial.motion != BodyMotion::Kinematic) continue;
        bodies_[id].position = initial.position + time*initial.linear_velocity;
        bodies_[id].angle = initial.angle + time*initial.angular_velocity;
        moving = true;
    }
    if (moving) normalize_samples();
}

bool SceneBoundaries::predict_dynamics(const Vec2 &gravity, double dt) {
    bool dynamic = false;
    // This is a fluid-side velocity PREDICTION, not an update to Bullet. Starting
    // from its authoritative snapshot prevents gravity from being applied twice.
    bodies_ = rigid_world_->snapshot();
    for (auto &body : bodies_) {
        if (body.motion != BodyMotion::Dynamic) continue;
        body.linear_velocity += dt*gravity;
        dynamic = true;
    }
    if (dynamic) synchronize_samples();
    return dynamic;
}

bool SceneBoundaries::finish_dynamics(const PressureReactions<2> &density,
                                      const PressureReactions<2> &divergence, double dt,
                                      RigidContactStats<2> &contact) {
    // Static-only scenes need no solid work. Kinematic scenes still step the
    // engine so it follows prescribed geometry and diagnoses solid intersections.
    const bool moving = std::any_of(bodies_.begin(), bodies_.end(), [](const auto &body) {
        return body.motion != BodyMotion::Static;
    });
    if (!moving) return false;
    rigid_world_->apply_pressure(density, divergence);
    rigid_world_->step(dt, contact);
    bodies_ = rigid_world_->snapshot();
    normalize_samples();
    return true;
}

template <int D>
TankBoundaries<D>::TankBoundaries(const Config<D> &config)
    : tank_(config.tank), walls_(tank_walls<D>(config.tank)), spacing_(config.spacing),
      mass_(config.mass()) {}

template <int D>
bool TankBoundaries<D>::within_wall(const TankWall &wall, const Vec<D> &point,
                                    double tolerance) const {
    // Written as "inside" tests (>= and <=), like the former 2D code, so that a NaN
    // coordinate counts as outside the wall, exactly as before.
    for (int axis = 0; axis < D; ++axis)
        if (axis != wall.axis && !(point[axis] >= tank_.min[axis] - tolerance &&
                                   point[axis] <= tank_.max[axis] + tolerance))
            return false;
    return true;
}

template <int D> void TankBoundaries<D>::reset_contacts(std::size_t particle_count) {
    // Every particle starts on the inside of every wall (2D: {+1, +1, -1}).
    std::array<int, wall_count> inside;
    for (int id = 0; id < wall_count; ++id)
        inside[id] = walls_[id].inside;
    wall_side_.assign(particle_count, inside);
}

template <int D>
void TankBoundaries<D>::constrain_velocity(Particles<D> &particles, double dt,
                                           bool before_advection, StepStats<D> &stats) {
    // Explicit frictionless, zero-restitution contact. Boundary SPH support alone
    // cannot prevent an under-dense free-surface particle from entering a wall.
    // Constrain velocities, never clip positions after integration.
    for (std::size_t i = 0; i < particles.position.size(); ++i) {
        const Vec<D> &position = particles.position[i];
        Vec<D> &velocity = particles.velocity[i];
        const Vec<D> velocity_before = velocity;
        const double contact_tolerance = 1e-10 * spacing_;

        // Keep the approach side across roundoff at contact and legitimate spills over the rim.
        auto constrain_wall = [&](int wall_id) {
            const TankWall &wall = walls_[wall_id];
            const int axis = wall.axis;
            const double distance = position[axis] - wall.coordinate;
            if (std::abs(distance) > contact_tolerance)
                wall_side_[i][wall_id] = distance > 0.0 ? 1 : -1;
            const int side = wall_side_[i][wall_id];

            // Before moving particles, cap the normal component at the swept contact location.
            if (before_advection) {
                if (side * velocity[axis] >= 0.0)
                    return;
                if (std::abs(distance) <= contact_tolerance &&
                    within_wall(wall, position, contact_tolerance)) {
                    velocity[axis] = 0.0;
                    return;
                }
                const double hit_time = -distance / velocity[axis];
                if (hit_time < 0.0 || hit_time > dt)
                    return;
                // Where the particle reaches the wall plane; only the tangential
                // coordinates (all axes except the wall's own) are used below.
                Vec<D> hit_point;
                for (int other = 0; other < D; ++other)
                    hit_point[other] = position[other] + std::max(hit_time, 0.0) * velocity[other];
                if (within_wall(wall, hit_point, contact_tolerance))
                    velocity[axis] = -distance / dt;

            } else if (std::abs(distance) <= contact_tolerance &&
                       within_wall(wall, position, contact_tolerance) &&
                       side * velocity[axis] < 0.0) {
                // After advection, suppress inward velocity only at existing contacts.
                velocity[axis] = 0.0;
            }
        };
        // Two passes account for a tangential change from another wall at corners.
        for (int pass = 0; pass < 2; ++pass)
            for (int wall_id = 0; wall_id < wall_count; ++wall_id)
                constrain_wall(wall_id);

        // Log only the velocity change caused by this explicit wall constraint.
        // The angular impulse about the world origin is a scalar in 2D, a vector in 3D.
        if ((velocity - velocity_before).squaredNorm() > 0.0) {
            ++stats.wall_contacts;
            stats.contact_kinetic_change +=
                0.5 * mass_ * (velocity.squaredNorm() - velocity_before.squaredNorm());
            stats.contact_impulse += mass_ * (velocity - velocity_before);
            stats.contact_world_angular_impulse +=
                cross(position, Vec<D>(mass_ * (velocity - velocity_before)));
        }
    }
}

template <int D>
void TankBoundaries<D>::check_crossing(std::size_t i, const Vec<D> &previous, const Vec<D> &next,
                                       StepStats<D> &stats) const {
    auto check_wall = [&](int id) {
        const TankWall &wall = walls_[id];
        const int axis = wall.axis;
        const double previous_distance = previous[axis] - wall.coordinate,
                     next_distance = next[axis] - wall.coordinate;
        const double eps = 1e-10 * spacing_;
        if (std::abs(previous_distance) <= eps) {
            if (wall_side_[i][id] * next_distance >= -eps)
                return;
        } else if (previous_distance * next_distance >= 0.0 || std::abs(next_distance) <= eps) {
            return;
        }
        const double crossing_fraction =
            std::clamp(-previous_distance / (next_distance - previous_distance), 0.0, 1.0);
        // Where the straight path crosses the wall plane; only tangential coordinates matter.
        Vec<D> crossing_point;
        for (int other = 0; other < D; ++other)
            crossing_point[other] =
                previous[other] + crossing_fraction * (next[other] - previous[other]);
        if (within_wall(wall, crossing_point, 0.0))
            stats.wall_crossing_depth =
                std::max(stats.wall_crossing_depth, std::abs(next_distance));
    };
    for (int id = 0; id < wall_count; ++id)
        check_wall(id);
}

// Explicit instantiation for both dimensions: everything the tank clamp uses
// (Config<D> fields, Particles<D>, StepStats<D>) is now generic.
template class TankBoundaries<2>;
template class TankBoundaries<3>;
} // namespace apple
