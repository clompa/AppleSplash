#pragma once
#include "types.h"

namespace apple {
/**
 * @brief Convergence and kinetic-energy changes from one DFSPH correction.
 * kinetic_change includes contact; contact_kinetic_change is that included subset.
 */
struct ProjectionStats {
    int iterations = 0, eligible = 0;
    double initial_mean = 0.0, final_mean = 0.0, final_max = 0.0, kinetic_change = 0.0;
    // Positive compression after the initial guess, and the actual stopping measure:
    // signed-residual magnitude on active pressure, positive residual elsewhere.
    double after_warm_mean = 0.0, final_pressure_mean = 0.0;
    double contact_kinetic_change = 0.0;
    bool converged = true;
};

/**
 * @brief Diagnostics for the most recently completed timestep, not cumulative totals.
 */
struct StepStats {
    double dt = 0.0, wall_seconds = 0.0;
    ProjectionStats density, divergence;
    std::size_t wall_contacts = 0;
    double contact_kinetic_change = 0.0, wall_crossing_depth = 0.0;
    // Standalone contact when divergence pressure is disabled; not projection work.
    double post_advection_contact_kinetic_change = 0.0;
    Vec2 contact_impulse{0.0, 0.0};
};

} // namespace apple
