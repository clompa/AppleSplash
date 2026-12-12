#include "bullet_rigid_world_3d.h"
#include "config.h"
#include "rigid_frame_3d.h"
#include "rigid_geometry.h"
#include <Eigen/LU>
#include <algorithm>
#include <btBulletDynamicsCommon.h>
#include <cmath>
#include <stdexcept>

namespace apple {
namespace {
/** Bullet conversions are confined to this adapter; fluid code uses Eigen. */
btVector3 bullet_vector(const Vec3 &v) {
    return {v.x(), v.y(), v.z()};
}
Vec3 vector(const btVector3 &v) {
    return {v.x(), v.y(), v.z()};
}
btQuaternion bullet_rotation(const Eigen::Quaterniond &q) {
    return {q.x(), q.y(), q.z(), q.w()};
}
Eigen::Quaterniond rotation(const btQuaternion &q) {
    return {q.w(), q.x(), q.y(), q.z()};
}

/** R_world,principal = R_world,body * Q_body,principal; both origins are COM. */
btTransform engine_pose(const RigidBody3D &body, const PrincipalFrame3D &frame) {
    const Eigen::Quaterniond q(body.orientation.toRotationMatrix() * frame.body_from_principal);
    return btTransform(bullet_rotation(q.normalized()), bullet_vector(body.position));
}

/** Inverse world inertia for an impulse about the physical COM. */
Eigen::Matrix3d inverse_world_inertia(const RigidBody3D &body) {
    const Eigen::Matrix3d r = body.orientation.toRotationMatrix();
    return r * body.inertia.inverse() * r.transpose();
}
Vec3 point_velocity(const RigidBody3D &body, const Vec3 &point) {
    return body.linear_velocity + body.angular_velocity.cross(point - body.position);
}
} // namespace

/** Own Bullet resources in dependency order, following the existing 2D adapter. */
struct BulletRigidWorld3D::Impl {
    struct Entry {
        std::unique_ptr<btCollisionShape> shape;
        std::unique_ptr<btRigidBody> body; // Destroyed before its shape.
    };
    RigidContactSettings settings;
    double spacing, margin, thickness, time = 0;
    Vec3 gravity;
    std::vector<RigidBody3D> initial, state;
    std::vector<PrincipalFrame3D> frames;

    // The ordinary 3D dispatcher needs no planar algorithms or axis locks.
    btDefaultCollisionConfiguration collision_config;
    btCollisionDispatcher dispatcher{&collision_config};
    btDbvtBroadphase broadphase;
    btSequentialImpulseConstraintSolver solver;
    btDiscreteDynamicsWorld world{&dispatcher, &broadphase, &solver, &collision_config};
    std::vector<std::unique_ptr<Entry>> entries;
    std::vector<btRigidBody *> scene_bodies;

    Impl(const Config<3> &config, const std::vector<RigidBody3D> &bodies)
        : settings(config.rigid_contact), spacing(config.spacing),
          margin(rigid_collision_margin(settings, spacing)),
          thickness(rigid_wall_thickness(settings, spacing)), gravity(config.gravity),
          initial(bodies), state(bodies), frames(bodies.size()),
          scene_bodies(bodies.size(), nullptr) {
        if (bodies.size() != config.objects.size() + 1)
            throw std::invalid_argument("3D rigid bodies disagree with configured mesh objects");
        world.setGravity(bullet_vector(gravity));
        auto &info = world.getSolverInfo();
        info.m_numIterations = settings.max_solver_iterations;
        info.m_restitutionVelocityThreshold = settings.restitution_threshold;
        info.m_splitImpulse = true;
        info.m_splitImpulsePenetrationThreshold = 0;
        info.m_linearSlop = 0;
        world.getDispatchInfo().m_allowedCcdPenetration = margin;

        // Mass/inertia come from the original physical mesh, not its collision
        // approximation. Each object gets an internal principal-axis basis.
        add_tank(config.tank);
        for (std::size_t id = 1; id < initial.size(); ++id) {
            frames[id] = principal_frame(initial[id].inertia);
            add_mesh(config.objects.at(id - 1), initial[id], id);
        }
    }

    ~Impl() {
        for (const auto &entry : entries)
            world.removeRigidBody(entry->body.get());
    }

    /** Configure a spatial body, with no damping/friction and explicit inertia.
     * Scene owner 0 is the tank assembly; wall indexes follow tank_walls<3>().
     */
    void add_body(std::unique_ptr<btCollisionShape> shape, const RigidBody3D &b, std::size_t id,
                  int wall) {
        auto entry = std::make_unique<Entry>();
        entry->shape = std::move(shape);
        entry->shape->setMargin(margin);
        const bool dynamic = b.motion == BodyMotion::Dynamic;
        Vec3 moments = Vec3::Zero();
        if (dynamic)
            moments = frames[id].inertia;
        btRigidBody::btRigidBodyConstructionInfo construction(
            dynamic ? b.mass : 0, nullptr, entry->shape.get(), bullet_vector(moments));
        entry->body = std::make_unique<btRigidBody>(construction);
        auto *body = entry->body.get();

        // setCenterOfMassTransform also rotates Bullet's inverse inertia tensor.
        // Merely setting the collision-object transform would leave it stale.
        body->setCenterOfMassTransform(engine_pose(b, frames[id]));
        body->setInterpolationWorldTransform(body->getWorldTransform());
        body->setLinearVelocity(bullet_vector(b.linear_velocity));
        body->setAngularVelocity(bullet_vector(b.angular_velocity));
        body->setUserIndex(static_cast<int>(id));
        body->setUserIndex2(wall);
        body->setContactProcessingThreshold(0);
        body->setFriction(0);
        body->setRestitution(wall >= 0 ? 1 : settings.restitution);
        body->setDamping(0, 0);
        body->setActivationState(DISABLE_DEACTIVATION);

        // Bullet 3.24's implicit-body gyroscopic term handles spatial rotation
        // of anisotropic bodies. Kinematic bodies instead follow their trajectory.
        body->setFlags(body->getFlags() | BT_ENABLE_GYROSCOPIC_FORCE_IMPLICIT_BODY);
        if (b.motion == BodyMotion::Kinematic)
            body->setCollisionFlags(
                (body->getCollisionFlags() & ~btCollisionObject::CF_STATIC_OBJECT) |
                btCollisionObject::CF_KINEMATIC_OBJECT);
        if (!settings.enabled)
            body->setCollisionFlags(body->getCollisionFlags() |
                                    btCollisionObject::CF_NO_CONTACT_RESPONSE);
        world.addRigidBody(body, btBroadphaseProxy::DefaultFilter, btBroadphaseProxy::AllFilter);
        if (wall < 0)
            scene_bodies.at(id) = body;
        entries.push_back(std::move(entry));
    }

    /** Convex contact proxy in principal coordinates. This does not modify the
     * physical mesh, its mass properties, inset surface or SPH samples.
     * Bullet's margin adds a small contact envelope outside this hull.
     */
    void add_mesh(const ObjectConfig<3> &object, const RigidBody3D &b, std::size_t id) {
        auto hull = std::make_unique<btConvexHullShape>();
        const auto &q = frames[id].body_from_principal;
        for (const auto &vertex : object.asset->physical.vertices)
            hull->addPoint(bullet_vector(Vec3(q.transpose() * vertex)), false);
        hull->optimizeConvexHull();
        hull->recalcLocalAabb();
        add_body(std::move(hull), b, id, -1);
    }

    /** Five outward-thickness wall boxes keep the tank open above its rim. */
    void add_tank(const Box3 &tank) {
        const Vec3 size = tank.max - tank.min;
        const Vec3 center = 0.5 * (tank.min + tank.max);
        const double t = thickness;
        RigidBody3D wall;
        const auto add_wall = [&](const Vec3 &position, const Vec3 &dimensions, int index) {
            wall.position = position;
            wall.size = dimensions;
            add_body(std::make_unique<btBoxShape>(bullet_vector(Vec3(0.5 * dimensions))), wall, 0,
                     index);
        };
        add_wall({center.x(), tank.min.y() - t / 2, center.z()},
                 {size.x() + 2 * t, t, size.z() + 2 * t}, 0);
        add_wall({tank.min.x() - t / 2, center.y(), center.z()}, {t, size.y(), size.z()}, 1);
        add_wall({tank.max.x() + t / 2, center.y(), center.z()}, {t, size.y(), size.z()}, 2);
        add_wall({center.x(), center.y(), tank.min.z() - t / 2}, {size.x() + 2 * t, size.y(), t},
                 3);
        add_wall({center.x(), center.y(), tank.max.z() + t / 2}, {size.x() + 2 * t, size.y(), t},
                 4);
    }

    /** Convert engine principal-frame poses back to ORIGINAL asset body axes. */
    void pull_state() {
        for (std::size_t id = 1; id < state.size(); ++id) {
            auto &s = state[id];
            if (s.motion != BodyMotion::Dynamic)
                continue;
            const auto &body = *scene_bodies[id];
            const auto &pose = body.getWorldTransform();
            const Eigen::Matrix3d r = rotation(pose.getRotation()).toRotationMatrix();
            s.orientation =
                Eigen::Quaterniond(r * frames[id].body_from_principal.transpose()).normalized();
            s.position = vector(pose.getOrigin());
            s.linear_velocity = vector(body.getLinearVelocity());
            s.angular_velocity = vector(body.getAngularVelocity());
            if (!s.position.allFinite() || !s.orientation.coeffs().allFinite() ||
                !s.linear_velocity.allFinite() || !s.angular_velocity.allFinite())
                throw std::runtime_error("Non-finite spatial Bullet body state");
        }
    }

    /** Prescribe the end pose; Bullet derives contact velocities from successive
     * transforms. Keeping interpolation at the old pose is important here.
     */
    void prescribe(double end_time) {
        for (std::size_t id = 1; id < state.size(); ++id) {
            if (initial[id].motion != BodyMotion::Kinematic)
                continue;
            advance_kinematic(state[id], initial[id], end_time);
            scene_bodies[id]->setWorldTransform(engine_pose(state[id], frames[id]));
            world.updateSingleAabb(scene_bodies[id]);
        }
    }

    /** Limit maximum point travel using the physical COM bounding radius, which
     * also works for asymmetric meshes whose COM is not the box center.
     */
    int substeps(double dt) const {
        double required = 1;
        const double travel = 0.25 * std::min(spacing, thickness);
        for (std::size_t id = 1; id < state.size(); ++id) {
            const auto &b = state[id];
            if (b.motion == BodyMotion::Static)
                continue;
            const double spin = b.angular_velocity.norm();
            const double speed = b.linear_velocity.norm() + spin * b.radius + dt * gravity.norm();
            required = std::max(required, std::ceil(dt * speed / travel));
            required = std::max(required, std::ceil(dt * spin / 0.05));
        }
        if (!std::isfinite(required) || required > settings.max_substeps)
            throw std::runtime_error("Bullet solid substep budget exceeded; reduce the timestep");
        return static_cast<int>(required);
    }

    /** Record actual applied normal impulses. Work uses a frozen substep-start
     * pose/inertia; it is an impulse ledger, not total gyroscopic integration work.
     * Positive-gap cached manifold impulses are excluded, as in the 2D adapter.
     */
    void record_contacts(std::vector<RigidBody3D> before, double elapsed,
                         RigidContactStats<3> &stats) {
        for (int m = 0; m < dispatcher.getNumManifolds(); ++m) {
            const auto *manifold = dispatcher.getManifoldByIndexInternal(m);
            const auto *a = manifold->getBody0(), *b = manifold->getBody1();
            const bool object_a = a->getUserIndex() > 0;
            const auto *object = object_a ? a : b;
            const auto *wall = object_a ? b : a;
            if (object->getUserIndex() <= 0 || wall->getUserIndex2() < 0)
                continue;
            const auto id = static_cast<std::size_t>(object->getUserIndex());
            // Manifolds can retain separated cached points. Only impulses
            // actually solved at contact belong in the physical ledger.
            for (int p = 0; p < manifold->getNumContacts(); ++p) {
                const auto &point = manifold->getContactPoint(p);
                stats.max_penetration =
                    std::max(stats.max_penetration, -double(point.getDistance()));
                if (settings.enabled && state[id].motion == BodyMotion::Kinematic &&
                    point.getDistance() < -margin)
                    throw std::runtime_error(
                        "Prescribed Bullet object intersects the tank; change its trajectory");
                if (point.getDistance() > manifold->getContactProcessingThreshold() ||
                    state[id].motion != BodyMotion::Dynamic || !settings.enabled ||
                    point.getAppliedImpulse() <= 0)
                    continue;

                // Manifold normals point B -> A. Use the object's own contact
                // point to form the impulse lever about its pre-integration COM.
                auto &old = before[id];
                const Vec3 normal =
                    vector(object_a ? point.m_normalWorldOnB : -point.m_normalWorldOnB);
                const Vec3 x =
                    vector(object_a ? point.getPositionWorldOnA() : point.getPositionWorldOnB());
                const Vec3 impulse = double(point.getAppliedImpulse()) * normal;
                const Vec3 spin = (x - old.position).cross(impulse);
                const Eigen::Matrix3d inverse = inverse_world_inertia(old);
                const double work =
                    old.linear_velocity.dot(impulse) + old.angular_velocity.dot(spin) +
                    0.5 * impulse.squaredNorm() / old.mass + 0.5 * spin.dot(inverse * spin);
                const double v_before = point_velocity(old, x).dot(normal);
                old.linear_velocity += impulse / old.mass;
                old.angular_velocity += inverse * spin;
                const double v_after = point_velocity(state[id], x).dot(normal);
                // Preserve the application point and original COM so recorded
                // angular impulses can be shifted to other reference origins.
                stats.events.push_back({id, static_cast<std::size_t>(wall->getUserIndex2()),
                                        elapsed, v_before, v_after, work, x, normal, old.position,
                                        impulse, spin});
                stats.impulse += impulse;
                stats.world_angular_impulse += x.cross(impulse);
                stats.kinetic_change += work;
            }
        }
    }
};

BulletRigidWorld3D::BulletRigidWorld3D(const Config<3> &config,
                                       const std::vector<RigidBody3D> &initial)
    : impl_(std::make_unique<Impl>(config, initial)) {}
BulletRigidWorld3D::~BulletRigidWorld3D() = default;
std::vector<RigidBody3D> BulletRigidWorld3D::snapshot() const {
    return impl_->state;
}

void BulletRigidWorld3D::apply_pressure(const PressureReactions<3> &density,
                                        const PressureReactions<3> &divergence) {
    auto &w = *impl_;
    for (std::size_t id = 1; id < w.state.size(); ++id) {
        if (w.state[id].motion != BodyMotion::Dynamic)
            continue;
        const auto &d = density.bodies.at(id), &v = divergence.bodies.at(id);
        const auto jd = d.total(), jv = v.total();
        const Vec3 center = w.state[id].position;
        const Vec3 impulse = jd.linear + jv.linear;
        const Vec3 spin = jd.angular + jv.angular + (d.origin - center).cross(jd.linear) +
                          (v.origin - center).cross(jv.linear);

        // These are WORLD-frame impulses, already integrated over time. Bullet
        // uses its rotated principal inertia; no dt or extra per-sample torque.
        w.scene_bodies[id]->applyCentralImpulse(bullet_vector(impulse));
        w.scene_bodies[id]->applyTorqueImpulse(bullet_vector(spin));
    }
    w.pull_state();
}

void BulletRigidWorld3D::step(double dt, RigidContactStats<3> &stats) {
    auto &w = *impl_;
    try {
        const int count = w.substeps(dt);
        const double subdt = dt / count;
        for (int step = 0; step < count; ++step) {
            auto before = w.state;
            for (auto &body : before)
                if (body.motion == BodyMotion::Dynamic)
                    body.linear_velocity += subdt * w.gravity;

            // Gravity is integrated physically by Bullet exactly once. maxSubSteps=0
            // disables its hidden fixed-step accumulator, preserving our fluid dt.
            const double elapsed = (step + 1) * subdt;
            w.prescribe(w.time + elapsed);
            w.world.stepSimulation(subdt, 0);
            w.pull_state();
            w.record_contacts(std::move(before), elapsed, stats);
            ++stats.substeps;
        }
        w.time += dt;
    } catch (...) {
        stats.step_completed = false;
        throw;
    }
}
} // namespace apple
