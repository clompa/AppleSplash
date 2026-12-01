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
 */
struct RigidContactEvent {
    std::size_t body, wall;
    double time, normal_before, normal_after, kinetic_change;
    Vec2 point, normal, origin, impulse;
    double angular_impulse;

};
struct RigidContactStats {
    std::vector<RigidContactEvent> events;
    Vec2 impulse{0, 0};            // Total impulse delivered TO dynamic bodies.
    double world_angular_impulse = 0.0, kinetic_change = 0.0;
    double max_penetration = 0.0;
    int substeps = 0;
    // Completion reports finite planar state, not constraint convergence.
    bool step_completed = true;
};

/** Resolved physical contact scales used by Bullet and recorded in metadata. */
double rigid_collision_margin(const RigidContactSettings &settings, double spacing);
double rigid_wall_thickness(const RigidContactSettings &settings, double spacing);
} // namespace apple
