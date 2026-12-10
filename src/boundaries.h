#pragma once
#include "particles.h"
#include "rigid_body.h"
#include "solver_stats.h"
#include <array>
#include <cstddef>
#include <memory>

namespace apple {
template <int D> struct Config;
class BulletRigidWorld;
/** Shared sample data, indexed by stable sample ID; all arrays have equal size.
 * Body-local positions remain fixed on a rigid body. World positions/velocities
 * are derived from its current rigid pose and velocities.
 * Akinci effective volumes describe boundary support, independently of body mass.
 */
struct BoundarySamples {
    Positions2 local_position;       // Relative to the owning body's origin [m].
    Positions2 position;             // World positions read by SPH and the viewer [m].
    Positions2 velocity;             // V + omega cross world lever arm [m/s].
    // Akinci V_b: effective area [m²] with our 2D kernel; volume [m³] in future 3D.
    std::vector<double> volume;
    std::vector<std::size_t> body_id; // Index into the owning body array.
};

/** SPH sample owner and read-only rigid snapshots. Shapes determine local geometry;
 * normalization and all fluid pressure operators use one combined sample set.
 */
class SceneBoundaries {
  public:
    explicit SceneBoundaries(const Config<2> &config);
    ~SceneBoundaries();
    const BoundarySamples &samples() const { return samples_; }
    const std::vector<RigidBody2D> &bodies() const { return bodies_; }
    /** Advance prescribed poses to absolute simulation time; synchronize samples
     * and recompute combined normalization. Call between, never inside, solves.
     */
    void set_time(double time);
    /** Predict SPH boundary velocities only; Bullet applies physical gravity later. */
    bool predict_dynamics(const Vec2 &gravity, double dt);
    /** Apply reactions and step Bullet only AFTER both fluid stages. */
    bool finish_dynamics(const PressureReactions &density, const PressureReactions &divergence,
                         double dt, RigidContactStats &contact);

  private:
    std::vector<RigidBody2D> bodies_;
    BoundarySamples samples_;
    std::vector<RigidBody2D> initial_bodies_;
    double support_radius_;
    std::unique_ptr<BulletRigidWorld> rigid_world_; // Physical rigid state lives in Bullet.
    void normalize_samples();
    void append_body(const RigidBody2D &body, const Positions2 &local_positions);
    void synchronize_samples();
};

/** Finite, frictionless tank contact, separate from SPH sample ownership.
 * Persistent side labels resolve contact roundoff and allow spills above the rim.
 * Positions are never clipped. All contact work is accumulated in StepStats.
 */
class TankBoundaries {
  public:
    explicit TankBoundaries(const Config<2> &config);
    void reset_contacts(std::size_t particle_count);
    /** Restrict swept crossings before advection, or inward velocity at contact afterward. */
    void constrain_velocity(Particles<2> &particles, double dt, bool before_advection,
                            StepStats &stats);
    /** Inspect an actual displacement without changing position or velocity. */
    void check_crossing(std::size_t i, const Vec2 &previous, const Vec2 &next,
                        StepStats &stats) const;

  private:
    Box2 tank_;
    double spacing_, mass_;
    std::vector<std::array<int, 3>> wall_side_;
};
} // namespace apple
