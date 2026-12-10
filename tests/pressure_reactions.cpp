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

Vec2 momentum(const Particles<2> &p, double mass) {
    Vec2 result = Vec2::Zero();
    for (const auto &v : p.velocity) result += mass*v;
    return result;
}
double angular_momentum(const Particles<2> &p, double mass) {
    double result = 0;
    for (std::size_t i = 0; i < p.position.size(); ++i)
        result += mass * cross2(p.position[i], p.velocity[i]);
    return result;
}

void check_balance(const Particles<2> &before, const Particles<2> &after, double mass,
                   const PressureReactions<2> &reactions) {
    Vec2 balance = momentum(after, mass) - momentum(before, mass);
    double angular = angular_momentum(after, mass) - angular_momentum(before, mass);
    // Convert each spin impulse about its solve origin into a WORLD-origin
    // angular impulse. Fluid-fluid central pressure pairs cancel internally.
    for (const auto &body : reactions.bodies) {
        const auto impulse = body.total();
        balance += impulse.linear;
        angular += impulse.angular + cross2(body.origin, impulse.linear);
    }
    near(balance.norm(), 0, "linear impulse balance");
    near(angular, 0, "angular impulse balance");
}

void signed_pair_reference(BodyShape shape, double depth) {
    const auto c = scene(shape, depth);
    const SceneBoundaries<2> boundaries(c);
    const auto &samples = boundaries.samples();
    Particles<2> p;
    p.position = {{0.17, 0.025}, {0.24, 0.035}, {0.29, 0.10}, {0.14, 0.17}};
    p.velocity.assign(p.position.size(), Vec2(0.02, -0.03));
    SphOperators<2> geometry(c, samples);
    geometry.rebuild(p, samples);
    PressureReactions<2> reactions;
    reactions.reset(boundaries.bodies());
    const auto before = p;
    const std::vector<double> coefficients = {0.002, -0.003, 0.004, -0.001};

    // Independent all-pairs reference, not production neighbor lists/cached pairs.
    // Its torque uses each sample's lever arm about the body origin. A fluid point
    // gives the same torque for a central pressure pair, but zeroing the lever arm
    // at the body center would lose the angular reaction.
    CubicSpline2D kernel(c.support_radius);
    std::vector<Vec2> expected(2, Vec2::Zero());
    std::vector<double> torque(2, 0.0);
    for (std::size_t i = 0; i < p.position.size(); ++i)
        for (std::size_t b = 0; b < samples.position.size(); ++b) {
            const Vec2 impulse = c.mass() * coefficients[i] * samples.volume[b] *
                                 kernel.gradient(p.position[i]-samples.position[b]);
            const auto id = samples.body_id[b];
            expected[id] += impulse;
            torque[id] += cross2(samples.position[b]-boundaries.bodies()[id].position, impulse);
        }
    geometry.apply_pressure(p, coefficients, &reactions, PressureApplication::WarmStart);
    check_balance(before, p, c.mass(), reactions);
    for (std::size_t id = 0; id < expected.size(); ++id) {
        check(expected[id].norm() > 1e-8, "both tank and object receive pressure impulse");
        near((reactions.bodies[id].total().linear-expected[id]).norm(), 0, "all-pairs reaction");
        near(reactions.bodies[id].total().angular, torque[id], "all-pairs torque");
        check(reactions.bodies[id].iterations.applied_pairs == 0, "source separation");
    }

    // Diagnostic evaluation/rebuild is not pressure application. Zero increments
    // likewise contribute no pairs, even when an old nonzero ledger exists.
    const auto recorded = reactions.bodies[1].total();
    geometry.update_rates(p);
    geometry.rebuild(p, samples);
    geometry.apply_pressure(p, std::vector<double>(p.velocity.size(), 0), &reactions);
    check(reactions.bodies[1].total().applied_pairs == recorded.applied_pairs, "no trial reactions");
    check(reactions.bodies[1].total().linear == recorded.linear, "measurement leaves reactions unchanged");

    // Apply the opposite SIGNED coefficient: pressure release must cancel the
    // previous impulse. Keep its source separate; no tensile clamp belongs here.
    auto release = coefficients;
    for (auto &coefficient : release) coefficient *= -1;
    geometry.apply_pressure(p, release, &reactions, PressureApplication::Iteration);
    for (const auto &body : reactions.bodies) {
        near(body.total().linear.norm(), 0, "signed pressure release cancellation");
        near(body.total().angular, 0, "signed torque cancellation");
        check(body.warm_start.applied_pairs == body.iterations.applied_pairs, "each pair counted once");
    }
    check_balance(before, p, c.mass(), reactions);
}

void solver_warm_start(BodyShape shape, bool density) {
    const auto c = scene(shape);
    const SceneBoundaries<2> boundaries(c);
    Particles<2> initial;
    initial.position = {{0.285, 0.10}};
    initial.velocity = {{-10, -0.2}};
    SphOperators<2> geometry(c, boundaries.samples());
    geometry.rebuild(initial, boundaries.samples());

    // Contact is deliberately distant while SPH samples stay in their real scene.
    // This isolates the pressure budget, including the actual applied warm guess.
    auto distant = c;
    distant.tank = {{10, 10}, {11, 11}};
    TankBoundaries<2> walls(distant), control_walls(distant);
    walls.reset_contacts(1);
    control_walls.reset_contacts(1);
    const SolverSettings settings{1e-8, 1e-8, 0.25, 2, 1, 200, true};
    DfsphSolver<2> solver(settings), control(settings);
    PressureReactions<2> reactions;
    for (int round = 0; round < 2; ++round) {
        auto p = initial, unmeasured = initial;
        StepStats<2> step, control_step;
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
        if (round == 1)
            check(reactions.bodies[1].warm_start.applied_pairs > 0, "actual warm start recorded");
    }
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

void disabled_pressure_contact() {
    // Retained tank contact can change fluid momentum while divergence pressure
    // is disabled. That change must remain in contact diagnostics alone.
    Config<2> c;
    c.spacing = c.boundary_spacing = 0.025;
    c.support_radius = 0.1;
    c.block = {{0.2, 0.2}, {0.3, 0.3}};
    c.gravity = Vec2::Zero();
    c.divergence_correction = false;
    Simulation<2> sim(c);
    sim.particles().position = {{0.2, 0.0}};
    sim.particles().velocity = {{0, -1}};
    sim.refresh_geometry();
    sim.step();
    check(sim.stats().contact_impulse.norm() > 0, "contact fixture applies impulse");
    for (const auto *stage : {&sim.stats().density_pressure, &sim.stats().divergence_pressure})
        for (const auto &body : stage->bodies)
            check(body.total().applied_pairs == 0, "contact is not pressure");
}
} // namespace

int main() {
    try {
        for (auto shape : {BodyShape::Circle, BodyShape::Rectangle}) {
            for (double depth : {0.7, 2.3}) signed_pair_reference(shape, depth);
            for (bool density : {true, false}) solver_warm_start(shape, density);
        }
        step_budgets_and_recording();
        disabled_pressure_contact();
        std::cout << "Pressure reactions: pair budgets, signed release, warm starts, stages and recording passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
