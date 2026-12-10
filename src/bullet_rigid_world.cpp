#include "bullet_rigid_world.h"
#include "config.h"
#include "rigid_geometry.h"
#include <btBulletDynamicsCommon.h>
#include <BulletCollision/CollisionDispatch/btBox2dBox2dCollisionAlgorithm.h>
#include <BulletCollision/CollisionDispatch/btConvex2dConvex2dAlgorithm.h>
#include <BulletCollision/CollisionShapes/btBox2dShape.h>
#include <BulletCollision/CollisionShapes/btConvex2dShape.h>
#include <BulletCollision/NarrowPhaseCollision/btMinkowskiPenetrationDepthSolver.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace apple {
namespace {
/** Conversions keep Bullet's planar embedding at the adapter boundary. */
btVector3 xyz(const Vec2 &v) { return {v.x(), v.y(), 0}; }
Vec2 xy(const btVector3 &v) { return {v.x(), v.y()}; }
btTransform transform(const Vec2 &position, double angle) {
    return btTransform(btQuaternion(btVector3(0, 0, 1), angle), xyz(position));
}

/** Velocity at a contact point, using a snapshot at the same reference origin. */
Vec2 point_velocity(const RigidBody2D &body, const Vec2 &point) {
    const Vec2 r = point-body.position;
    return body.linear_velocity + body.angular_velocity*Vec2(-r.y(), r.x());
}
}

double rigid_collision_margin(const RigidContactSettings &s, double spacing) {
    return s.collision_margin > 0 ? s.collision_margin : 0.01*spacing;
}
double rigid_wall_thickness(const RigidContactSettings &s, double spacing) {
    return s.wall_thickness > 0 ? s.wall_thickness : spacing;
}

/** Own dependent Bullet resources together, with explicit destruction order. */
struct BulletRigidWorld::Impl {
    struct Entry {
        std::unique_ptr<btConvexShape> child; // Only the circular 2D wrapper needs a child.
        std::unique_ptr<btConvexShape> shape;
        std::unique_ptr<btRigidBody> body;
    };
    RigidContactSettings settings;
    double spacing, margin, thickness, time = 0;
    Vec2 gravity;
    std::vector<RigidBody2D> initial, state;

    // Algorithms refer to these solvers for their entire lifetime. The world is
    // destroyed before dispatcher/algorithms; bodies are removed explicitly below.
    btDefaultCollisionConfiguration collision_config;
    btVoronoiSimplexSolver simplex;
    btMinkowskiPenetrationDepthSolver penetration;
    btConvex2dConvex2dAlgorithm::CreateFunc convex_algorithm{&simplex, &penetration};
    btBox2dBox2dCollisionAlgorithm::CreateFunc box_algorithm;
    btCollisionDispatcher dispatcher{&collision_config};
    btDbvtBroadphase broadphase;
    btSequentialImpulseConstraintSolver solver;
    btDiscreteDynamicsWorld world{&dispatcher, &broadphase, &solver, &collision_config};
    std::vector<std::unique_ptr<Entry>> entries;
    std::vector<btRigidBody *> scene_bodies;

    /** Assemble the CPU rigid world and its planar collision dispatch. */
    Impl(const Config<2> &config, const std::vector<RigidBody2D> &bodies)
        : settings(config.rigid_contact), spacing(config.spacing),
          margin(rigid_collision_margin(settings, spacing)),
          thickness(rigid_wall_thickness(settings, spacing)), gravity(config.gravity),
          initial(bodies), state(bodies), scene_bodies(bodies.size(), nullptr) {
        // Follow Bullet's Planar2D example: 2D narrow-phase algorithms plus locked
        // out-of-plane motion. No fluid particles are inserted into this world.
        dispatcher.registerCollisionCreateFunc(CONVEX_2D_SHAPE_PROXYTYPE, CONVEX_2D_SHAPE_PROXYTYPE, &convex_algorithm);
        dispatcher.registerCollisionCreateFunc(BOX_2D_SHAPE_PROXYTYPE, CONVEX_2D_SHAPE_PROXYTYPE, &convex_algorithm);
        dispatcher.registerCollisionCreateFunc(CONVEX_2D_SHAPE_PROXYTYPE, BOX_2D_SHAPE_PROXYTYPE, &convex_algorithm);
        dispatcher.registerCollisionCreateFunc(BOX_2D_SHAPE_PROXYTYPE, BOX_2D_SHAPE_PROXYTYPE, &box_algorithm);
        world.setGravity(xyz(gravity));

        // Preserve zero friction/damping and make contact iterations explicit.
        // Split impulse corrects overlap separately from physical momentum.
        auto &info = world.getSolverInfo();
        info.m_numIterations = settings.max_solver_iterations;
        info.m_restitutionVelocityThreshold = settings.restitution_threshold;
        info.m_splitImpulse = true;
        info.m_splitImpulsePenetrationThreshold = 0;
        info.m_linearSlop = 0;
        world.getDispatchInfo().m_allowedCcdPenetration = margin;
        add_tank(config.tank);
        for (std::size_t id = 1; id < initial.size(); ++id)
            add_body(initial[id], id, -1);
    }

    ~Impl() {
        // Bullet does not own the bodies/shapes. Remove bodies while all resources
        // are alive; unique_ptr members then release them in dependency order.
        for (const auto &entry : entries)
            world.removeRigidBody(entry->body.get());
    }

    /** Build physical shapes; Akinci's inward sample offset never enters Bullet. */
    void add_body(const RigidBody2D &b, std::size_t id, int wall) {
        auto entry = std::make_unique<Entry>();
        if (b.shape == BodyShape::Circle) {
            entry->child = std::make_unique<btCylinderShapeZ>(btVector3(b.radius, b.radius, margin));
            entry->child->setMargin(margin);
            entry->shape = std::make_unique<btConvex2dShape>(entry->child.get());
        } else {
            entry->shape = std::make_unique<btBox2dShape>(btVector3(b.size.x()/2, b.size.y()/2, 0));
        }
        entry->shape->setMargin(margin);

        // Supply the physical slice inertia explicitly. A sphere's inertia would
        // be wrong for our 2D disk, even though both have a circular outline.
        const bool dynamic = b.motion == BodyMotion::Dynamic;
        btRigidBody::btRigidBodyConstructionInfo construction(dynamic ? b.mass : 0, nullptr,
            entry->shape.get(), btVector3(0, 0, dynamic ? b.inertia : 0));
        entry->body = std::make_unique<btRigidBody>(construction);
        auto *body = entry->body.get();
        body->setWorldTransform(transform(b.position, b.angle));
        body->setInterpolationWorldTransform(body->getWorldTransform());
        body->setLinearFactor(btVector3(1, 1, 0));
        body->setAngularFactor(btVector3(0, 0, 1));
        body->setLinearVelocity(xyz(b.linear_velocity));
        body->setAngularVelocity(btVector3(0, 0, b.angular_velocity));

        // Stable scene IDs survive engine allocation/reordering. All tank pieces
        // share owner 0, with userIndex2 identifying the floor/left/right wall.
        body->setUserIndex(static_cast<int>(id));
        body->setUserIndex2(wall);
        // Resolve physical contact, not positive-gap speculative constraints.
        // Otherwise repeated pre-impact constraints can consume restitution before
        // the shapes touch. Explicit motion substeps bound the resulting overlap.
        body->setContactProcessingThreshold(0);
        body->setFriction(0);
        body->setRestitution(settings.restitution);
        body->setDamping(0, 0);
        body->setActivationState(DISABLE_DEACTIVATION);
        if (b.motion == BodyMotion::Kinematic)
            body->setCollisionFlags((body->getCollisionFlags() & ~btCollisionObject::CF_STATIC_OBJECT) |
                                    btCollisionObject::CF_KINEMATIC_OBJECT);
        if (!settings.enabled)
            body->setCollisionFlags(body->getCollisionFlags() | btCollisionObject::CF_NO_CONTACT_RESPONSE);

        // Contact restitution is the product of the two materials in Bullet.
        // Walls use 1, so the object's configured coefficient is the pair value.
        if (wall >= 0) body->setRestitution(1);
        world.addRigidBody(body, btBroadphaseProxy::DefaultFilter, btBroadphaseProxy::AllFilter);
        if (wall < 0) scene_bodies.at(id) = body;
        entries.push_back(std::move(entry));
    }

    /** Three finite boxes extend OUT of the tank, preserving its inner faces. */
    void add_tank(const Box2 &tank) {
        const Vec2 size = tank.max-tank.min;
        const double t = thickness;
        RigidBody2D wall;
        wall.shape = BodyShape::Rectangle;
        wall.size = {size.x()+2*t, t};
        wall.position = {(tank.min.x()+tank.max.x())/2, tank.min.y()-t/2};
        add_body(wall, 0, 0);
        wall.size = {t, size.y()};
        wall.position = {tank.min.x()-t/2, (tank.min.y()+tank.max.y())/2};
        add_body(wall, 0, 1);
        wall.position.x() = tank.max.x()+t/2;
        add_body(wall, 0, 2);
    }

    /** Pull only dynamic state; prescribed poses retain their exact analytic angle. */
    void pull_state() {
        for (std::size_t id = 1; id < state.size(); ++id) {
            auto &s = state[id];
            const auto &body = *scene_bodies[id];
            if (s.motion != BodyMotion::Dynamic) continue;
            const auto &pose = body.getWorldTransform();
            const double angle = std::atan2(pose.getBasis()[1][0], pose.getBasis()[0][0]);
            s.angle += std::remainder(angle-s.angle, 2*std::acos(-1.0));
            s.position = xy(pose.getOrigin());
            s.linear_velocity = xy(body.getLinearVelocity());
            s.angular_velocity = body.getAngularVelocity().z();

            // Reject invalid mechanics immediately. Planarity is enforced by the
            // factors above; no position clipping or fluid projection is used.
            if (!s.position.allFinite() || !s.linear_velocity.allFinite() ||
                !std::isfinite(s.angle) || !std::isfinite(s.angular_velocity) ||
                std::abs(pose.getOrigin().z()) > 1e-10)
                throw std::runtime_error("Invalid/non-planar Bullet body state");
        }
    }

    /** Move actuators to this substep's end, allowing Bullet to derive their rate. */
    void prescribe(double end_time) {
        for (std::size_t id = 1; id < state.size(); ++id) {
            if (initial[id].motion != BodyMotion::Kinematic) continue;
            auto &s = state[id];
            s.position = initial[id].position + end_time*initial[id].linear_velocity;
            s.angle = initial[id].angle + end_time*initial[id].angular_velocity;
            scene_bodies[id]->setWorldTransform(transform(s.position, s.angle));
            world.updateSingleAabb(scene_bodies[id]);
        }
    }

    /** Limit point displacement and angular sweep, including pure rotation.
     * Bullet's built-in translational CCD alone does not protect rotating corners.
     */
    int substeps(double dt) const {
        double required = 1;
        const double travel = 0.25*std::min(spacing, thickness);
        for (std::size_t id = 1; id < state.size(); ++id) {
            const auto &b = state[id];
            if (b.motion == BodyMotion::Static) continue;
            const double radius = b.shape == BodyShape::Circle ? b.radius : 0.5*b.size.norm();
            const double speed = b.linear_velocity.norm() + std::abs(b.angular_velocity)*radius + dt*gravity.norm();
            required = std::max(required, std::ceil(dt*speed/travel));
            required = std::max(required, std::ceil(dt*std::abs(b.angular_velocity)/0.05));
        }
        if (!std::isfinite(required) || required > settings.max_substeps)
            throw std::runtime_error("Bullet solid substep budget exceeded; reduce the timestep");
        return static_cast<int>(required);
    }

    /** Record applied manifold impulses, not trial impulses from solver iterations.
     * Point velocities bracket the substep, not an exact continuous impact time.
     * Event work is the work of each normal impulse in deterministic ledger order.
     */
    void record_contacts(std::vector<RigidBody2D> before, double elapsed, RigidContactStats<2> &stats) {
        for (int m = 0; m < dispatcher.getNumManifolds(); ++m) {
            const auto *manifold = dispatcher.getManifoldByIndexInternal(m);
            const auto *a = manifold->getBody0(), *b = manifold->getBody1();
            const bool object_a = a->getUserIndex() > 0;
            const auto *object = object_a ? a : b;
            const auto *wall = object_a ? b : a;
            if (object->getUserIndex() <= 0 || wall->getUserIndex2() < 0) continue;
            const auto id = static_cast<std::size_t>(object->getUserIndex());
            for (int p = 0; p < manifold->getNumContacts(); ++p) {
                const auto &point = manifold->getContactPoint(p);
                stats.max_penetration = std::max(stats.max_penetration, -double(point.getDistance()));
                if (settings.enabled && state[id].motion == BodyMotion::Kinematic && point.getDistance() < -margin)
                    throw std::runtime_error("Prescribed Bullet object intersects the tank; change its trajectory");
                // Persistent manifolds can retain a previous warm-start impulse
                // on a now-separated point. Bullet only solves points within its
                // processing threshold: exclude cached, UNAPPLIED impulses here.
                if (point.getDistance() > manifold->getContactProcessingThreshold()) continue;
                if (state[id].motion != BodyMotion::Dynamic || !settings.enabled || point.getAppliedImpulse() <= 0) continue;

                // Bullet's normal points from B to A. Use the body's own surface
                // point so its lever arm matches the solver's torque convention.
                const Vec2 normal = xy(object_a ? point.m_normalWorldOnB : -point.m_normalWorldOnB);
                const Vec2 x = xy(object_a ? point.getPositionWorldOnA() : point.getPositionWorldOnB());
                auto &old = before[id];
                const Vec2 impulse = double(point.getAppliedImpulse())*normal;
                const double spin = cross2(x-old.position, impulse);
                const double work = old.linear_velocity.dot(impulse) + old.angular_velocity*spin +
                    0.5*impulse.squaredNorm()/old.mass + 0.5*spin*spin/old.inertia;
                const double v_before = point_velocity(old, x).dot(normal);
                old.linear_velocity += impulse/old.mass;
                old.angular_velocity += spin/old.inertia;
                const double v_after = point_velocity(state[id], x).dot(normal);

                // These impulses exclude Bullet's split positional stabilization.
                // Keep that distinction explicit in metadata and downstream plots.
                stats.events.push_back({id, static_cast<std::size_t>(wall->getUserIndex2()), elapsed,
                    v_before, v_after, work, x, normal, old.position, impulse, spin});
                stats.impulse += impulse;
                stats.world_angular_impulse += cross2(x, impulse);
                stats.kinetic_change += work;
            }
        }
    }
};

BulletRigidWorld::BulletRigidWorld(const Config<2> &config, const std::vector<RigidBody2D> &initial)
    : impl_(std::make_unique<Impl>(config, initial)) {}
BulletRigidWorld::~BulletRigidWorld() = default;
std::vector<RigidBody2D> BulletRigidWorld::snapshot() const { return impl_->state; }

void BulletRigidWorld::apply_pressure(const PressureReactions<2> &density, const PressureReactions<2> &divergence) {
    auto &world = *impl_;
    for (std::size_t id = 1; id < world.state.size(); ++id) {
        if (world.state[id].motion != BodyMotion::Dynamic) continue;
        const auto &d = density.bodies.at(id), &v = divergence.bodies.at(id);
        const auto jd = d.total(), jv = v.total();
        const Vec2 center = world.state[id].position;
        const Vec2 impulse = jd.linear+jv.linear;
        const double spin = jd.angular+jv.angular + cross2(d.origin-center, jd.linear) +
                            cross2(v.origin-center, jv.linear);

        // Impulses already contain their time integral: do not multiply by dt or
        // apply a second per-sample torque on top of this accumulated spin impulse.
        world.scene_bodies[id]->applyCentralImpulse(xyz(impulse));
        world.scene_bodies[id]->applyTorqueImpulse(btVector3(0, 0, spin));
    }
    world.pull_state();
}

void BulletRigidWorld::step(double dt, RigidContactStats<2> &stats) {
    auto &w = *impl_;
    try {
        const int count = w.substeps(dt);
        const double subdt = dt/count;
        for (int step = 0; step < count; ++step) {
            auto before = w.state;
            for (auto &body : before)
                if (body.motion == BodyMotion::Dynamic) body.linear_velocity += subdt*w.gravity;

            // maxSubSteps=0 advances exactly subdt; it disables Bullet's hidden
            // fixed-step accumulator. Bullet alone integrates physical gravity.
            const double elapsed = (step+1)*subdt;
            w.prescribe(w.time+elapsed);
            w.world.stepSimulation(subdt, 0);
            w.pull_state();
            w.record_contacts(std::move(before), elapsed, stats);
            ++stats.substeps;
        }
        w.time += dt;
        // Bullet exposes the iteration LIMIT, not the number actually executed.
        // The recorder writes the latter as unavailable rather than inventing it.
    } catch (...) {
        stats.step_completed = false;
        throw;
    }
}
} // namespace apple
