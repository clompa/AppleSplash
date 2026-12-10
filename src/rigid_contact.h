#pragma once
#include "pressure_reactions.h"

namespace apple {
/** Bullet rigid contact, independent of Akinci fluid pressure/friction.
 * Zero distances select scale-aware defaults resolved once by the adapter.
 * Solid substeps limit point travel/rotation; they do not substep the fluid.
 */
struct RigidContactSettings {
    bool enabled = true;
    double restitution = 0.0, restitution_threshold = 0.05;
    double collision_margin = 0.0; // [m]; default 0.01*fluid_spacing.
    double wall_thickness = 0.0;   // [m]; default fluid_spacing, extending OUTWARD.
    int max_solver_iterations = 64, max_substeps = 4096;
};

/** One applied Bullet normal-contact impulse. A step may have several such
 * records at different solid substeps/origins. Angular units are kg*m²/s.
 * Time is a substep endpoint, not an analytic continuous time of impact.
 * Fields are filled by the adapter (no defaults), as before.
 */
template <int D> struct RigidContactEvent {
    std::size_t body, wall;
    double time, normal_before, normal_after, kinetic_change;
    Vec<D> point, normal, origin, impulse;
    Angular<D> angular_impulse;
};
template <int D> struct RigidContactStats {
    std::vector<RigidContactEvent<D>> events;
    Vec<D> impulse = Vec<D>::Zero(); // Total impulse delivered TO dynamic bodies.
    Angular<D> world_angular_impulse = zero_angular<D>();
    double kinetic_change = 0.0;
    double max_penetration = 0.0;
    int substeps = 0;
    // Completion reports finite rigid state, not constraint convergence.
    bool step_completed = true;
};

/** Resolved physical contact scales used by Bullet and recorded in metadata. */
double rigid_collision_margin(const RigidContactSettings &settings, double spacing);
double rigid_wall_thickness(const RigidContactSettings &settings, double spacing);
} // namespace apple
