#include "timestep.h"
#include "config.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace apple {
double choose_timestep(const Config &config, const Particles &particles, double time,
                       double previous_dt, std::size_t step_count) {
    double dt = config.initial_dt;

    // A fixed run retains initial_dt; an adaptive run also limits growth and motion.
    if (config.adaptive) {
        double max_speed = 0.0;
        for (const auto &v : particles.velocity)
            max_speed = std::max(max_speed, v.norm());
        const double velocity_bound = config.cfl * config.spacing / std::max(max_speed, 1e-12);
        const double acceleration_bound =
            std::sqrt(config.cfl * config.spacing / std::max(config.gravity.norm(), 1e-12));
        dt = std::min({step_count == 0 ? config.initial_dt : 1.1 * previous_dt, config.max_dt,
                       velocity_bound, acceleration_bound});
        if (dt < config.min_dt)
            throw std::runtime_error("Stability bound requires timestep below min_dt");
    }

    // The final partial step may be shorter than the configured adaptive minimum.
    return std::min(dt, config.duration - time);
}

} // namespace apple
