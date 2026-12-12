#include "timestep.h"
#include "config.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace apple {
template <int D>
double choose_timestep(const Config<D> &config, const Particles<D> &particles, double time,
                       double previous_dt, std::size_t step_count,
                       const std::vector<RigidBody<D>> &bodies) {
    double dt = config.initial_dt;

    // Bound the speed of the entire PHYSICAL surface, including rotating corners.
    // Constant angular speed still causes centripetal point acceleration omega²*r.
    // Dynamic points also accelerate under gravity; prescribed objects do not.
    double boundary_speed = 0.0, boundary_acceleration = 0.0;
    for (const auto &body : bodies) {
        if (body.motion == BodyMotion::Static)
            continue;
        // Mesh radius is measured about its COM; half a box diagonal can be too
        // small when an asymmetric body's COM is away from its box center.
        const double radius = body.shape == BodyShape::Circle || body.shape == BodyShape::Mesh ?
            body.radius : 0.5 * body.size.norm();
        // |omega|: std::abs in 2D, the vector norm in 3D. |omega|² equals omega*omega
        // bitwise in 2D, since std::abs only clears the sign bit.
        const double spin = magnitude(body.angular_velocity);
        boundary_speed = std::max(boundary_speed, body.linear_velocity.norm() + spin * radius);
        boundary_acceleration = std::max(boundary_acceleration,
            spin * spin * radius +
            (body.motion == BodyMotion::Dynamic ? config.gravity.norm() : 0.0));
    }

    // A fixed run retains initial_dt; an adaptive run also limits growth and motion.
    if (config.adaptive) {
        double max_speed = boundary_speed;
        for (const auto &v : particles.velocity)
            max_speed = std::max(max_speed, v.norm());
        const double velocity_bound = config.cfl * config.spacing / std::max(max_speed, 1e-12);
        const double acceleration_bound =
            std::sqrt(config.cfl * config.spacing /
                      std::max({config.gravity.norm(), boundary_acceleration, 1e-12}));
        dt = std::min({step_count == 0 ? config.initial_dt : 1.1 * previous_dt, config.max_dt,
                       velocity_bound, acceleration_bound});
        if (dt < config.min_dt)
            throw std::runtime_error("Stability bound requires timestep below min_dt");
    }

    // A fixed run must not silently ignore a fast prescribed wall. Refuse an
    // unsafe requested step rather than secretly changing its fixed cadence.
    const double motion_bound = std::min(
        config.cfl * config.spacing / std::max(boundary_speed, 1e-12),
        std::sqrt(config.cfl * config.spacing / std::max(boundary_acceleration, 1e-12)));
    if (!config.adaptive && std::min(dt, config.duration - time) > motion_bound)
        throw std::runtime_error("Fixed timestep exceeds boundary motion bound; use adaptive time");

    // The final partial step may be shorter than the configured adaptive minimum.
    return std::min(dt, config.duration - time);
}

// Explicit instantiation of the function template for both dimensions.
template double choose_timestep<2>(const Config<2> &, const Particles<2> &, double, double,
                                   std::size_t, const std::vector<RigidBody<2>> &);
template double choose_timestep<3>(const Config<3> &, const Particles<3> &, double, double,
                                   std::size_t, const std::vector<RigidBody<3>> &);

} // namespace apple
