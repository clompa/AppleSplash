#pragma once
#include "rigid_contact.h"
#include <memory>

namespace apple {
template <int D> struct Config;

/** Solid mechanics adapter: Bullet owns physical pose and velocity.
 * Fluid code exchanges only our 2D snapshots and pressure impulse ledgers.
 * The private implementation keeps Bullet types out of SPH headers.
 */
class BulletRigidWorld {
  public:
    BulletRigidWorld(const Config<2> &config, const std::vector<RigidBody2D> &initial);
    ~BulletRigidWorld();
    BulletRigidWorld(const BulletRigidWorld &) = delete;
    BulletRigidWorld &operator=(const BulletRigidWorld &) = delete;

    /** Return engine state, retaining our stable body IDs and physical metadata. */
    std::vector<RigidBody2D> snapshot() const;
    /** Consume actual applied pressure impulses once; angular impulses are
     * translated from each fluid stage's origin to the current center of mass.
     */
    void apply_pressure(const PressureReactions<2> &density, const PressureReactions<2> &divergence);
    /** Advance exactly dt, with gravity and solid contact, then record impulses.
     * Large solid motion is divided explicitly; there is no hidden time accumulator.
     */
    void step(double dt, RigidContactStats<2> &stats);

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
} // namespace apple
