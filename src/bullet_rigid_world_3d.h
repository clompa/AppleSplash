#pragma once
#include "rigid_contact.h"
#include <memory>

namespace apple {
template <int D> struct Config;

/** Spatial solid-mechanics adapter, with the same coupling interface as 2D.
 * Bullet owns pose/velocity; snapshots use the ORIGINAL asset's COM axes.
 * Collision hulls are separate from the physical mesh and Akinci samples.
 * All Bullet types and principal-frame bookkeeping stay in the implementation.
 */
class BulletRigidWorld3D {
  public:
    BulletRigidWorld3D(const Config<3> &config, const std::vector<RigidBody3D> &initial);
    ~BulletRigidWorld3D();
    BulletRigidWorld3D(const BulletRigidWorld3D &) = delete;
    BulletRigidWorld3D &operator=(const BulletRigidWorld3D &) = delete;

    /** Return physical state in asset coordinates, with world-frame velocities. */
    std::vector<RigidBody3D> snapshot() const;
    /** Apply both stages' actual pressure impulses once, shifted to the COM. */
    void apply_pressure(const PressureReactions<3> &density,
                        const PressureReactions<3> &divergence);
    /** Advance exactly dt under gravity/contact, recording applied normal impulses.
     * Explicit solid substeps bound translation and rotation, as in the 2D adapter.
     */
    void step(double dt, RigidContactStats<3> &stats);

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
} // namespace apple
