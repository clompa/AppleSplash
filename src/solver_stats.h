#pragma once
#include "types.h"
#include "pressure_reactions.h"
#include "rigid_contact.h"
#include "particle_removal.h"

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
 * D-dimensional: impulses are Vec<D>, angular impulses Angular<D> (scalar in 2D).
 */
template <int D> struct StepStats {
    double dt = 0.0, wall_seconds = 0.0;
    ProjectionStats density, divergence;
    // Nonzero cached entries cleared this step; density/divergence count separately.
    std::size_t warm_start_history_resets = 0;
    ParticleRemoval<D> particle_removal; // Outgoing state at this step's endpoint.
    // Body impulses from pressure only; tank contact remains in contact_impulse.
    PressureReactions<D> density_pressure, divergence_pressure;
    RigidContactStats<D> rigid_contact;
    // Endpoint containment diagnostic, evaluated before any domain removal.
    std::size_t fluid_object_entered = 0;
    std::size_t wall_contacts = 0;
    double contact_kinetic_change = 0.0, wall_crossing_depth = 0.0;
    // Standalone contact when divergence pressure is disabled; not projection work.
    double post_advection_contact_kinetic_change = 0.0;
    Vec<D> contact_impulse = Vec<D>::Zero();
    // Fluid–tank contact, about the world origin.
    Angular<D> contact_world_angular_impulse = zero_angular<D>();
};

} // namespace apple
