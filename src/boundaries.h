#pragma once
#include "particles.h"
#include "rigid_body.h"
#include "solver_stats.h"
#include <array>
#include <cstddef>
#include <memory>
#include <stdexcept>

namespace apple {
template <int D> struct Config;
class BulletRigidWorld;

/** Stand-in "engine" for scenes whose bodies are all static (in 3D for now: the tank).
 * It returns the bodies unchanged. SceneBoundaries never steps a static-only scene, so
 * apply_pressure/step are unreachable; they throw rather than silently do nothing.
 */
template <int D> class StaticRigidWorld {
  public:
    StaticRigidWorld(const Config<D> &, const std::vector<RigidBody<D>> &bodies)
        : bodies_(bodies) {
        for (const auto &body : bodies)
            if (body.motion != BodyMotion::Static)
                throw std::logic_error("StaticRigidWorld only holds static bodies");
    }
    std::vector<RigidBody<D>> snapshot() const { return bodies_; }
    void apply_pressure(const PressureReactions<D> &, const PressureReactions<D> &) {
        throw std::logic_error("StaticRigidWorld cannot move bodies");
    }
    void step(double, RigidContactStats<D> &) {
        throw std::logic_error("StaticRigidWorld cannot move bodies");
    }

  private:
    std::vector<RigidBody<D>> bodies_;
};

/** The rigid-body engine adapter used in dimension D: Bullet's planar setup in 2D.
 * 3D has only the static tank for now; a Bullet 3D adapter replaces this later.
 */
template <int D> struct RigidWorldOf;
template <> struct RigidWorldOf<2> { using type = BulletRigidWorld; };
template <> struct RigidWorldOf<3> { using type = StaticRigidWorld<3>; };

/** Shared sample data, indexed by stable sample ID; all arrays have equal size.
 * Body-local positions remain fixed on a rigid body. World positions/velocities
 * are derived from its current rigid pose and velocities.
 * Akinci effective volumes describe boundary support, independently of body mass.
 */
template <int D> struct BoundarySamples {
    Positions<D> local_position;     // Relative to the owning body's origin [m].
    Positions<D> position;           // World positions read by SPH and the viewer [m].
    Positions<D> velocity;           // V + omega cross world lever arm [m/s].
    // Akinci V_b: effective area [m²] with the 2D kernel; volume [m³] in 3D.
    std::vector<double> volume;
    std::vector<std::size_t> body_id; // Index into the owning body array.
};

/** SPH sample owner and read-only rigid snapshots, in D dimensions. Shapes determine
 * local geometry; normalization and all fluid pressure operators use one combined
 * sample set. Shape sampling, rotation and the rigid engine are dimension-specific
 * helpers; in 3D only the static tank exists so far.
 */
template <int D> class SceneBoundaries {
  public:
    explicit SceneBoundaries(const Config<D> &config);
    ~SceneBoundaries();
    const BoundarySamples<D> &samples() const { return samples_; }
    const std::vector<RigidBody<D>> &bodies() const { return bodies_; }
    /** Advance prescribed poses to absolute simulation time; synchronize samples
     * and recompute combined normalization. Call between, never inside, solves.
     */
    void set_time(double time);
    /** Predict SPH boundary velocities only; Bullet applies physical gravity later. */
    bool predict_dynamics(const Vec<D> &gravity, double dt);
    /** Apply reactions and step Bullet only AFTER both fluid stages. */
    bool finish_dynamics(const PressureReactions<D> &density,
                         const PressureReactions<D> &divergence, double dt,
                         RigidContactStats<D> &contact);

  private:
    using RigidWorld = typename RigidWorldOf<D>::type;
    std::vector<RigidBody<D>> bodies_;
    BoundarySamples<D> samples_;
    std::vector<RigidBody<D>> initial_bodies_;
    double support_radius_;
    std::unique_ptr<RigidWorld> rigid_world_; // Physical rigid state lives in the engine.
    void normalize_samples();
    void append_body(const RigidBody<D> &body, const Positions<D> &local_positions);
    void synchronize_samples();
};

/** One flat wall of the open-top tank: the line (2D) or plane (3D) where coordinate
 * "axis" equals "coordinate". It is finite: along every other axis it spans only the
 * tank's extent, so particles above the rim can spill over it.
 * inside = +1 if the tank interior lies at larger coordinates (floor, min walls),
 * -1 if it lies at smaller coordinates (max walls).
 */
struct TankWall {
    int axis;
    double coordinate;
    int inside;
};

/** Open-top tank with y up: the floor plus a min and a max wall per horizontal axis.
 * 2D: 3 walls (floor, x-min, x-max). 3D: 5 walls (floor, x-min, x-max, z-min, z-max).
 */
template <int D> constexpr int tank_wall_count = 2 * D - 1;

/** The walls in a fixed order: floor, then for each horizontal axis (x, then z) its
 * min and max wall. In 2D this is exactly the historical order floor, left, right.
 */
template <int D> std::array<TankWall, tank_wall_count<D>> tank_walls(const Box<D> &tank) {
    std::array<TankWall, tank_wall_count<D>> walls{};
    int id = 0;
    walls[id++] = {1, tank.min[1], +1}; // floor y = min.y; no ceiling (open top)
    for (int axis = 0; axis < D; ++axis) {
        if (axis == 1)
            continue; // y is vertical: the floor is its only wall
        walls[id++] = {axis, tank.min[axis], +1};
        walls[id++] = {axis, tank.max[axis], -1};
    }
    return walls;
}

/** Finite, frictionless tank contact, separate from SPH sample ownership, in D dimensions.
 * Persistent side labels resolve contact roundoff and allow spills above the rim.
 * Positions are never clipped. All contact work is accumulated in StepStats.
 * Compiled for D = 2 and D = 3.
 */
template <int D> class TankBoundaries {
  public:
    explicit TankBoundaries(const Config<D> &config);
    void reset_contacts(std::size_t particle_count);
    /** Restrict swept crossings before advection, or inward velocity at contact afterward. */
    void constrain_velocity(Particles<D> &particles, double dt, bool before_advection,
                            StepStats<D> &stats);
    /** Inspect an actual displacement without changing position or velocity. */
    void check_crossing(std::size_t i, const Vec<D> &previous, const Vec<D> &next,
                        StepStats<D> &stats) const;

  private:
    static constexpr int wall_count = tank_wall_count<D>;
    /** Does the point lie within the wall's finite extent (within tolerance) along every
     * axis other than the wall's own? In 2D that is the one tangential coordinate. */
    bool within_wall(const TankWall &wall, const Vec<D> &point, double tolerance) const;
    Box<D> tank_;
    std::array<TankWall, wall_count> walls_;
    double spacing_, mass_;
    // Per particle and wall: the side (+1/-1) it was last clearly on.
    std::vector<std::array<int, wall_count>> wall_side_;
};
} // namespace apple
