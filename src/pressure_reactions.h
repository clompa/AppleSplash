#pragma once
#include "rigid_body.h"
#include <vector>

namespace apple {
/** Source of an ACTUALLY APPLIED pressure increment, never a residual evaluation.
 * Signed release increments belong to Iteration, alongside positive increments.
 */
enum class PressureApplication { WarmStart, Iteration };

/** Planar cross product: positive angular impulse is counterclockwise. */
inline double cross2(const Vec2 &a, const Vec2 &b) {
    return a.x() * b.y() - a.y() * b.x();
}

/** Pressure impulse delivered to a body, for the configured physical slice.
 * Linear units: kg*m/s. Angular units: kg*m²/s, about its frozen solve origin.
 * The pair count excludes zero increments; it is not a solver iteration count.
 */
struct Impulse2D {
    Vec2 linear{0.0, 0.0};
    double angular = 0.0;
    std::size_t applied_pairs = 0;
};

/** One body's pressure reaction during ONE projection at a fixed geometry.
 * Circle/rectangle origins are their centers; the tank origin is tank.min.
 * Retain the origin because density and divergence can use different poses.
 */
struct BodyPressureReaction {
    Vec2 origin{0.0, 0.0};
    Impulse2D warm_start, iterations;
    Impulse2D total() const;
};

/** One projection's ledger. It never changes body velocities or includes contact.
 * Reset once before the solve; accumulate all applied warm/iteration increments.
 */
struct PressureReactions {
    std::vector<BodyPressureReaction> bodies;
    void reset(const std::vector<RigidBody2D> &state);
    void add(std::size_t body, const Vec2 &sample_position, const Vec2 &impulse,
             PressureApplication source);
};
} // namespace apple
