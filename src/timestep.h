#pragma once
#include "particles.h"
#include "rigid_body.h"
namespace apple {
template <int D> struct Config;
/** Fixed or conservative CFL/gravity-limited dt [s], shortened to the end time.
 * A final partial step may be below min_dt; other unusable stability bounds throw.
 * Generic in D: only particle speeds and the speed of body surfaces enter. Only D = 2
 * is compiled for now, because RigidBody<3> does not exist yet.
 */
template <int D>
double choose_timestep(const Config<D> &config, const Particles<D> &particles, double time,
                       double previous_dt, std::size_t step_count,
                       const std::vector<RigidBody<D>> &bodies = {});
} // namespace apple
