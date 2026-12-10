#include "output.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
void near(double value, double expected, const char *message) {
    check(std::abs(value-expected) < 2e-10 * std::max(1.0, std::abs(expected)), message);
}

Config<2> scene(BodyShape shape, double depth = 0.7) {
    // A body close to the floor makes a single fluid patch see BOTH owners.
    Config<2> c;
    c.tank = {{0, 0}, {1, 1}};
    c.block = {{0, 0}, {0.4, 0.3}};
    c.spacing = c.boundary_spacing = 0.02;
    c.support_radius = 0.08;
    c.slice_depth = depth;
    c.gravity = Vec2::Zero();
    // Physical dimensions and material stay independent of the boundary weights.
    ObjectConfig<2> object;
    object.id = "obstacle";
    object.position = {0.2, 0.10};
    object.radius = 0.065;
    object.size = {0.14, 0.08};
    object.density = 600;
    object.angle = 0.25;
    object.shape = shape;
    c.objects.push_back(object);
    c.validate();
    return c;
}

/** 3D tank only (objects are not supported in 3D yet). The tank is shifted away from
 * the world origin: its reaction origin is tank.min, so a missing origin x J term in
 * an angular budget cannot hide behind a zero origin. R = 2 spacings (3D default). */
Config<3> scene_3d() {
    Config<3> c;
    c.tank.min = Vec3(0.1, 0.05, -0.1);
    c.tank.max = c.tank.min + Vec3::Constant(0.4);
    c.block.min = c.tank.min;
    c.block.max = c.tank.min + Vec3::Constant(0.1);
    c.spacing = c.boundary_spacing = 0.02;
    c.support_radius = 2.0 * c.spacing;
    c.gravity = Vec3::Zero();
    c.validate();
    return c;
}

template <int D> Vec<D> momentum(const Particles<D> &p, double mass) {
    Vec<D> result = Vec<D>::Zero();
    for (const auto &v : p.velocity) result += mass*v;
    return result;
}
/** Sum m x × v about the world origin: a scalar in 2D, a vector in 3D. */
template <int D> Angular<D> angular_momentum(const Particles<D> &p, double mass) {
    Angular<D> result = zero_angular<D>();
    for (std::size_t i = 0; i < p.position.size(); ++i)
        result += mass * cross(p.position[i], p.velocity[i]);
    return result;
}

template <int D>
void check_balance(const Particles<D> &before, const Particles<D> &after, double mass,
                   const PressureReactions<D> &reactions) {
    Vec<D> balance = momentum(after, mass) - momentum(before, mass);
    Angular<D> angular = angular_momentum(after, mass) - angular_momentum(before, mass);
    // Convert each spin impulse about its solve origin into a WORLD-origin
    // angular impulse. Fluid-fluid central pressure pairs cancel internally.
    for (const auto &body : reactions.bodies) {
        const auto impulse = body.total();
        balance += impulse.linear;
        angular += impulse.angular + cross(body.origin, impulse.linear);
    }
    near(balance.norm(), 0, "linear impulse balance");
    near(magnitude(angular), 0, "angular impulse balance");
}

/** Fixed small velocity with a nonzero component on every axis. */
template <int D> Vec<D> drift_velocity() {
    Vec<D> v = Vec<D>::Zero();
    v[0] = 0.02;
    v[1] = -0.03;
    if constexpr (D == 3)
        v[2] = 0.01;
    return v;
}

template <int D> void signed_pair_reference(const Config<D> &c, const Positions<D> &positions) {
    const SceneBoundaries<D> boundaries(c);
    const auto &samples = boundaries.samples();
    const auto &bodies = boundaries.bodies();
    Particles<D> p;
    p.position = positions;
    p.velocity.assign(p.position.size(), drift_velocity<D>());
    SphOperators<D> geometry(c, samples);
    geometry.rebuild(p, samples);
    PressureReactions<D> reactions;
    reactions.reset(bodies);
    const auto before = p;
    const std::vector<double> coefficients = {0.002, -0.003, 0.004, -0.001};

    // Independent all-pairs reference, not production neighbor lists/cached pairs.
    // Its torque uses each sample's lever arm about the body origin. A fluid point
    // gives the same torque for a central pressure pair, but zeroing the lever arm
    // at the body center would lose the angular reaction.
    CubicSpline<D> kernel(c.support_radius);
    std::vector<Vec<D>> expected(bodies.size(), Vec<D>::Zero());
    std::vector<Angular<D>> torque(bodies.size(), zero_angular<D>());
    for (std::size_t i = 0; i < p.position.size(); ++i)
        for (std::size_t b = 0; b < samples.position.size(); ++b) {
            const Vec<D> impulse = c.mass() * coefficients[i] * samples.volume[b] *
                                   kernel.gradient(p.position[i]-samples.position[b]);
            const auto id = samples.body_id[b];
            expected[id] += impulse;
            torque[id] += cross(Vec<D>(samples.position[b]-bodies[id].position), impulse);
        }
    geometry.apply_pressure(p, coefficients, &reactions, PressureApplication::WarmStart);
    check_balance(before, p, c.mass(), reactions);
    for (std::size_t id = 0; id < expected.size(); ++id) {
        check(expected[id].norm() > 1e-8, "every body (tank and object) receives pressure impulse");
        near((reactions.bodies[id].total().linear-expected[id]).norm(), 0, "all-pairs reaction");
        near(magnitude(reactions.bodies[id].total().angular - torque[id]), 0, "all-pairs torque");
        check(reactions.bodies[id].iterations.applied_pairs == 0, "source separation");
    }

    // Diagnostic evaluation/rebuild is not pressure application. Zero increments
    // likewise contribute no pairs, even when an old nonzero ledger exists.
    const std::size_t last = bodies.size() - 1;
    const auto recorded = reactions.bodies[last].total();
    geometry.update_rates(p);
    geometry.rebuild(p, samples);
    geometry.apply_pressure(p, std::vector<double>(p.velocity.size(), 0), &reactions);
    check(reactions.bodies[last].total().applied_pairs == recorded.applied_pairs, "no trial reactions");
    check(reactions.bodies[last].total().linear == recorded.linear, "measurement leaves reactions unchanged");

    // Apply the opposite SIGNED coefficient: pressure release must cancel the
    // previous impulse. Keep its source separate; no tensile clamp belongs here.
    auto release = coefficients;
    for (auto &coefficient : release) coefficient *= -1;
    geometry.apply_pressure(p, release, &reactions, PressureApplication::Iteration);
    for (const auto &body : reactions.bodies) {
        near(body.total().linear.norm(), 0, "signed pressure release cancellation");
        near(magnitude(body.total().angular), 0, "signed torque cancellation");
        check(body.warm_start.applied_pairs == body.iterations.applied_pairs, "each pair counted once");
    }
    check_balance(before, p, c.mass(), reactions);
}

/** Density or divergence solve on a fluid patch; `watched` is the body whose
 * warm start must be nonzero in the second solve (object in 2D, tank in 3D). */
template <int D>
void solver_warm_start(const Config<D> &c, Particles<D> initial, bool density,
                       std::size_t watched) {
    const SceneBoundaries<D> boundaries(c);
    SphOperators<D> geometry(c, boundaries.samples());
    geometry.rebuild(initial, boundaries.samples());

    // Contact is deliberately distant while SPH samples stay in their real scene.
    // This isolates the pressure budget, including the actual applied warm guess.
    auto distant = c;
    distant.tank.min.setConstant(10.0);
    distant.tank.max.setConstant(11.0);
    TankBoundaries<D> walls(distant), control_walls(distant);
    walls.reset_contacts(initial.position.size());
    control_walls.reset_contacts(initial.position.size());
    const SolverSettings settings{1e-8, 1e-8, 0.25, 2, 1, 200, true};
    DfsphSolver<D> solver(settings), control(settings);
    PressureReactions<D> reactions;
    for (int round = 0; round < 2; ++round) {
        auto p = initial, unmeasured = initial;
        StepStats<D> step, control_step;
        reactions.reset(boundaries.bodies());
        if (density) {
            solver.solve_density(p, geometry, walls, 0.01, c.mass(), step, &reactions);
            control.solve_density(unmeasured, geometry, control_walls, 0.01, c.mass(), control_step);
        } else {
            solver.solve_divergence(p, geometry, walls, 0.01, c.mass(), step, &reactions);
            control.solve_divergence(unmeasured, geometry, control_walls, 0.01, c.mass(), control_step);
        }

        // Enabling accounting cannot change fluid arithmetic. In the second solve,
        // persistent history produces a nonzero warm start, which must be included.
        check(p.velocity == unmeasured.velocity, "accounting preserves applied fluid corrections");
        check(step.wall_contacts == 0, "isolated pressure solve has no contact");
        check_balance(initial, p, c.mass(), reactions);
        check(reactions.bodies[watched].total().applied_pairs > 0, "watched body receives pressure");
        if (round == 1)
            check(reactions.bodies[watched].warm_start.applied_pairs > 0, "actual warm start recorded");
    }
}

void solver_warm_start_2d(BodyShape shape, bool density) {
    Particles<2> initial;
    initial.position = {{0.285, 0.10}};
    initial.velocity = {{-10, -0.2}};
    solver_warm_start(scene(shape), initial, density, 1);
}

void solver_warm_start_3d(bool density) {
    // One particle just above the floor, moving fast toward it: compressed, and its
    // velocity converges on the floor samples, so both solves produce tank pressure.
    const Config<3> c = scene_3d();
    Particles<3> initial;
    initial.position = {c.tank.min + Vec3(0.2, 0.005, 0.2)};
    initial.velocity = {Vec3(0.3, -10, 0.2)};
    solver_warm_start(c, initial, density, 0);
}

void step_budgets_and_recording() {
    for (bool divergence : {true, false}) {
        auto c = scene(BodyShape::Rectangle);
        c.objects[0].position = {0.5, 0.5};
        c.objects[0].motion = BodyMotion::Kinematic;
        c.objects[0].linear_velocity = {0.02, 0.01};
        c.objects[0].angular_velocity = 0.4;
        c.block = {{0.3, 0.3}, {0.7, 0.7}};
        c.duration = 0.003;
        c.divergence_correction = divergence;
        c.write_frames = false; // Reaction cadence must not depend on fluid frames.
        Simulation<2> sim(c);
        for (std::size_t i = 0; i < sim.particles().position.size(); ++i)
            sim.particles().velocity[i] = -2.0*(sim.particles().position[i]-Vec2(0.5, 0.5));

        const auto dir = std::filesystem::temp_directory_path() /
            ("apple_reactions_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
        std::vector<Vec2> recorded_impulses = {Vec2::Zero()};
        {
            Recorder<2> recorder(dir, sim);
            recorder.record(sim);
            while (!sim.finished()) {
                const auto before = sim.particles();
                sim.step();
                Vec2 balance = momentum(sim.particles(), c.mass()) - momentum(before, c.mass());
                double angular = angular_momentum(sim.particles(), c.mass()) - angular_momentum(before, c.mass());

                // Density uses the start pose; divergence uses the end pose. Sum
                // world angular impulses, not torques about two different centers.
                for (const auto *stage : {&sim.stats().density_pressure, &sim.stats().divergence_pressure})
                    for (const auto &body : stage->bodies) {
                        balance += body.total().linear;
                        angular += body.total().angular + cross2(body.origin, body.total().linear);
                    }
                near(balance.norm(), 0, "whole-step pressure momentum budget");
                near(angular, 0, "whole-step angular budget across moving origins");
                check(sim.stats().wall_contacts == 0, "no unaccounted contact in step fixture");
                if (!divergence)
                    for (const auto &body : sim.stats().divergence_pressure.bodies)
                        check(body.total().applied_pairs == 0, "disabled divergence has no pressure reaction");
                recorded_impulses.push_back(sim.stats().density_pressure.bodies[1].total().linear);
                recorder.record(sim);
            }
            recorder.finish(sim);
        }

        // Constant prescribed motion is unaffected by the measured reactions.
        const auto &body = sim.rigid_bodies()[1];
        near((body.position-c.objects[0].position-c.duration*body.linear_velocity).norm(), 0, "prescribed pose");
        near(body.angle, c.objects[0].angle+c.duration*body.angular_velocity, "prescribed angle");
        check(body.linear_velocity == c.objects[0].linear_velocity, "reactions do not accelerate body");

        // One JSONL row per diagnostic sample, even though frame recording is off.
        std::ifstream in(dir / "pressure_reactions.jsonl");
        std::string line;
        std::size_t rows = 0;
        while (std::getline(in, line)) {
            const auto row = Json::parse(line);
            check(row.at("step") == rows, "sequential reaction record");
            check(row.at("divergence").at("enabled") == divergence, "recorded ablation flag");
            const auto &value = row.at("density").at("bodies").at(1).at("total").at("linear_impulse");
            const Vec2 actual(value.at(0).get<double>(), value.at(1).get<double>());
            check(actual == recorded_impulses.at(rows), "physical impulse JSON round trip");
            ++rows;
        }
        check(rows == sim.step_count()+1, "per-step reaction cadence");
        std::filesystem::remove_all(dir);
    }
}

/**
 * Complete fluid momentum budget of whole steps WITH gravity and tank contact.
 * The fluid momentum changes only through
 *   gravity        M g dt                                  (start positions),
 *   tank contact   contact_impulse                          (positions at contact time),
 *   pressure       - sum over stages and bodies of J        (the body reactions),
 * so   P_after - P_before = M g dt + contact - sum J,
 * and about the world origin
 *   L_after - L_before = sum_i m x_i,start × g dt + contact_world_angular
 *                        - sum (J_angular + origin × J_linear).
 * Advection does not change L (x moves along v, and v × v = 0); fluid-fluid pressure
 * pairs are central and cancel. XSPH stays off: it conserves P but not L exactly.
 * This is the exact, per-step form of "time-averaged tank pressure force = weight".
 */
template <int D>
void full_step_gravity_budget(Config<D> c, const char *label, bool expect_contact) {
    c.duration = 1.0; // stepped manually below
    c.write_frames = false;
    Simulation<D> sim(c);
    // Push the fluid toward the tank's lower corner so that it hits the walls.
    Vec<D> push = Vec<D>::Constant(-0.5);
    push[1] = -1.5;
    for (auto &v : sim.particles().velocity)
        v = push;
    // The first particle starts exactly on the floor, moving into it: contact at once.
    sim.particles().position[0][1] = c.tank.min[1];
    sim.refresh_geometry();

    const double mass = c.mass();
    const double fluid_mass = mass * static_cast<double>(sim.particles().position.size());
    std::size_t contacts = 0, pressure_pairs = 0;
    double worst = 0.0, worst_angular = 0.0, gravity_scale = 0.0;
    for (int step = 0; step < 30; ++step) {
        const auto before = sim.particles();
        sim.step();
        const auto &stats = sim.stats();

        Vec<D> expected = fluid_mass * stats.dt * c.gravity + stats.contact_impulse;
        Angular<D> expected_angular = stats.contact_world_angular_impulse;
        for (const auto &x : before.position)
            expected_angular += mass * stats.dt * cross(x, c.gravity);
        for (const auto *stage : {&stats.density_pressure, &stats.divergence_pressure})
            for (const auto &body : stage->bodies) {
                expected -= body.total().linear;
                expected_angular -= body.total().angular + cross(body.origin, body.total().linear);
                pressure_pairs += body.total().applied_pairs;
            }
        const Vec<D> residual = momentum(sim.particles(), mass) - momentum(before, mass) - expected;
        const Angular<D> residual_angular =
            angular_momentum(sim.particles(), mass) - angular_momentum(before, mass) - expected_angular;
        worst = std::max(worst, residual.norm());
        worst_angular = std::max(worst_angular, magnitude(residual_angular));
        gravity_scale = std::max(gravity_scale, fluid_mass * stats.dt * c.gravity.norm());
        contacts += stats.wall_contacts;
    }
    std::cout << label << ": gravity impulse/step ~" << gravity_scale << ", max residual linear "
              << worst << " angular " << worst_angular << ", contacts " << contacts
              << ", pressure pairs " << pressure_pairs << '\n';
    near(worst, 0, "full-step linear momentum budget with gravity and contact");
    near(worst_angular, 0, "full-step angular momentum budget with gravity and contact");
    check(pressure_pairs > 0, "budget fixture exercises boundary pressure");
    if (expect_contact)
        check(contacts > 0, "budget fixture exercises tank contact");
}

void full_step_gravity_budgets() {
    for (bool divergence : {true, false}) {
        // 2D, tank only, tank shifted from the world origin.
        Config<2> c2;
        c2.tank = {{-0.1, 0.05}, {0.2, 0.35}};
        c2.block = {c2.tank.min, c2.tank.min + Vec2(0.16, 0.1)};
        c2.spacing = c2.boundary_spacing = 0.02;
        c2.support_radius = 4.0 * c2.spacing;
        c2.divergence_correction = divergence;
        c2.validate();
        full_step_gravity_budget(c2, divergence ? "2D tank" : "2D tank, no divergence", true);

        // 2D with a dynamic circle: density reactions at the start pose, divergence
        // reactions at the end pose, Bullet moves the body in between steps.
        Config<2> c2o = scene(BodyShape::Circle);
        c2o.gravity = Vec2(0, -9.81);
        c2o.objects[0].motion = BodyMotion::Dynamic;
        c2o.objects[0].position = {0.2, 0.2};
        c2o.divergence_correction = divergence;
        c2o.validate();
        full_step_gravity_budget(c2o, divergence ? "2D dynamic circle" : "2D dynamic circle, no divergence",
                                 true);

        // 3D, tank only, tank shifted from the world origin.
        Config<3> c3;
        c3.tank.min = Vec3(-0.1, 0.05, 0.2);
        c3.tank.max = c3.tank.min + Vec3(0.2, 0.2, 0.2);
        c3.block.min = c3.tank.min;
        c3.block.max = c3.tank.min + Vec3(0.1, 0.06, 0.1);
        c3.spacing = c3.boundary_spacing = 0.02;
        c3.support_radius = 2.0 * c3.spacing;
        c3.divergence_correction = divergence;
        c3.validate();
        full_step_gravity_budget(c3, divergence ? "3D tank" : "3D tank, no divergence", true);
    }
}

template <int D> void disabled_pressure_contact(Config<D> c, const Vec<D> &on_floor) {
    // Retained tank contact can change fluid momentum while divergence pressure
    // is disabled. That change must remain in contact diagnostics alone.
    c.spacing = c.boundary_spacing = 0.025;
    c.support_radius = (D == 2 ? 4.0 : 2.0) * c.spacing;
    c.gravity = Vec<D>::Zero();
    c.divergence_correction = false;
    c.validate();
    Simulation<D> sim(c);
    Vec<D> down = Vec<D>::Zero();
    down[1] = -1.0;
    sim.particles().position = {on_floor};
    sim.particles().velocity = {down};
    sim.refresh_geometry();
    sim.step();
    check(sim.stats().contact_impulse.norm() > 0, "contact fixture applies impulse");
    for (const auto *stage : {&sim.stats().density_pressure, &sim.stats().divergence_pressure})
        for (const auto &body : stage->bodies)
            check(body.total().applied_pairs == 0, "contact is not pressure");
}

void disabled_pressure_contacts() {
    Config<2> c2;
    c2.block = {{0.2, 0.2}, {0.3, 0.3}};
    disabled_pressure_contact(c2, Vec2(0.2, 0.0));

    Config<3> c3;
    c3.tank.min = Vec3::Zero();
    c3.tank.max = Vec3::Ones();
    c3.block.min = Vec3::Constant(0.2);
    c3.block.max = Vec3::Constant(0.3);
    disabled_pressure_contact(c3, Vec3(0.2, 0.0, 0.4));
}
} // namespace

int main() {
    try {
        for (auto shape : {BodyShape::Circle, BodyShape::Rectangle}) {
            for (double depth : {0.7, 2.3})
                signed_pair_reference(scene(shape, depth),
                                      {{0.17, 0.025}, {0.24, 0.035}, {0.29, 0.10}, {0.14, 0.17}});
            for (bool density : {true, false}) solver_warm_start_2d(shape, density);
        }
        // 3D: four particles near the floor/x-wall/z-wall corner of a shifted tank.
        const Config<3> c3 = scene_3d();
        const Vec3 corner = c3.tank.min;
        signed_pair_reference(c3, {corner + Vec3(0.03, 0.025, 0.03), corner + Vec3(0.06, 0.015, 0.02),
                                   corner + Vec3(0.10, 0.03, 0.05), corner + Vec3(0.02, 0.05, 0.08)});
        for (bool density : {true, false}) solver_warm_start_3d(density);

        step_budgets_and_recording();
        full_step_gravity_budgets();
        disabled_pressure_contacts();
        std::cout << "Pressure reactions: pair budgets, signed release, warm starts, stages, "
                     "gravity budgets and recording passed (2D and 3D)\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
