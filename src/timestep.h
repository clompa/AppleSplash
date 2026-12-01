#pragma once
#include "particles.h"
#include "rigid_body.h"
namespace apple {
struct Config;
/** Fixed or conservative CFL/gravity-limited dt [s], shortened to the end time.
 * A final partial step may be below min_dt; other unusable stability bounds throw.
 */
double choose_timestep(const Config &config, const Particles &particles, double time,
                       double previous_dt, std::size_t step_count,
                       const std::vector<RigidBody2D> &bodies = {});
} // namespace apple
