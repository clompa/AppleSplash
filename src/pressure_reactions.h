#pragma once
#include "rigid_body.h"
#include <vector>

namespace apple {
/** Source of an ACTUALLY APPLIED pressure increment, never a residual evaluation.
 * Signed release increments belong to Iteration, alongside positive increments.
 */
enum class PressureApplication { WarmStart, Iteration };

/** Planar cross product: positive angular impulse is counterclockwise.
 * Name kept for 2D-only code; generic code calls cross() from types.h. */
inline double cross2(const Vec2 &a, const Vec2 &b) {
    return cross(a, b);
}

/** Pressure impulse delivered to a body (2D: for the configured physical slice).
 * Linear units: kg*m/s. Angular units: kg*m²/s, about its frozen solve origin;
 * a scalar in 2D, a vector in 3D (see Angular<D>).
 * The pair count excludes zero increments; it is not a solver iteration count.
 */
template <int D> struct Impulse {
    Vec<D> linear = Vec<D>::Zero();
    Angular<D> angular = zero_angular<D>();
    std::size_t applied_pairs = 0;
};
using Impulse2D = Impulse<2>;

/** One body's pressure reaction during ONE projection at a fixed geometry.
 * Circle/rectangle origins are their centers; the tank origin is tank.min.
 * Retain the origin because density and divergence can use different poses.
 */
template <int D> struct BodyPressureReaction {
    Vec<D> origin = Vec<D>::Zero();
    Impulse<D> warm_start, iterations;
    Impulse<D> total() const;
};

/** One projection's ledger. It never changes body velocities or includes contact.
 * Reset once before the solve; accumulate all applied warm/iteration increments.
 * Only D = 2 is compiled for now (reset needs RigidBody<D>, which exists only in 2D).
 */
template <int D> struct PressureReactions {
    std::vector<BodyPressureReaction<D>> bodies;
    void reset(const std::vector<RigidBody<D>> &state);
    void add(std::size_t body, const Vec<D> &sample_position, const Vec<D> &impulse,
             PressureApplication source);
};
} // namespace apple
