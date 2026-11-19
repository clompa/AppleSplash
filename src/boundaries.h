#pragma once
#include "particles.h"
#include "rigid_body.h"
#include "solver_stats.h"
#include <array>
#include <cstddef>

namespace apple {
struct Config;
/** Shared sample data, indexed by stable sample ID; all arrays have equal size.
 * Body-local positions remain fixed on a rigid body. World positions/velocities
 * are derived from its pose/motion; only static bodies are supported for now.
 * Akinci effective volumes describe boundary support, independently of body mass.
 */
struct BoundarySamples {
    Positions local_position;       // Relative to the owning body's origin [m].
    Positions position;             // World positions read by SPH and the viewer [m].
    Positions velocity;             // World velocities (currently all zero) [m/s].
    // Akinci V_b: effective area [m²] with our 2D kernel; volume [m³] in future 3D.
    std::vector<double> volume;
    std::vector<std::size_t> body_id; // Index into the owning body array.
};

/** Single-layer tank samples plus finite, frictionless geometric contact.
 * Persistent side labels resolve contact roundoff and allow spills above the rim.
 * Positions are never clipped. All contact work is accumulated in StepStats.
 */
class TankBoundaries {
  public:
    explicit TankBoundaries(const Config &config);
    void reset_contacts(std::size_t particle_count);
    const BoundarySamples &samples() const {
        return samples_;
    }
    /** The whole tank is one static body; contact segment IDs are separate. */
    const std::vector<RigidBody2D> &bodies() const {
        return bodies_;
    }
    /** Restrict swept crossings before advection, or inward velocity at contact afterward. */
    void constrain_velocity(Particles &particles, double dt, bool before_advection,
                            StepStats &stats);
    /** Inspect an actual displacement without changing position or velocity. */
    void check_crossing(std::size_t i, const Vec2 &previous, const Vec2 &next,
                        StepStats &stats) const;

  private:
    Box tank_;
    double spacing_, mass_;
    // Simulation owns these through TankBoundaries. Consumers receive read-only views.
    std::vector<RigidBody2D> bodies_;
    BoundarySamples samples_;
    std::vector<std::array<int, 3>> wall_side_;
};
} // namespace apple
