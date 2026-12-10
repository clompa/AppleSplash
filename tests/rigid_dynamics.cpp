#include "output.h"
#include "bullet_rigid_world.h"
#include "rigid_mass.h"
#include "timestep.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition) throw std::runtime_error(message);
}
void near(double value, double reference, const char *message) {
    check(std::abs(value-reference) < 5e-10*std::max(1.0, std::abs(reference)), message);
}

Config<2> scene(BodyShape shape) {
    // Small, well-resolved body far from tank contacts. Wet fixtures surround it;
    // dry fixtures below replace only the fluid block, preserving the same body.
    Config<2> c;
    c.tank = {{0, 0}, {1, 1}};
    c.block = {{0.3, 0.3}, {0.7, 0.7}};
    c.spacing = c.boundary_spacing = 0.02;
    c.support_radius = 0.08;
    c.slice_depth = 0.7;
    c.gravity = {0, -1};
    c.initial_dt = c.max_dt = 0.001;
    c.duration = 0.004;
    c.max_iterations = 1000;

    // Material density supplies mass; it never changes SPH boundary weights.
    ObjectConfig<2> object;
    object.id = "body";
    object.position = {0.5, 0.5};
    object.radius = 0.08;
    object.size = {0.20, 0.12};
    object.density = 1200;
    object.shape = shape;
    object.motion = BodyMotion::Dynamic;
    object.angle = 0.3;
    object.linear_velocity = {0.03, -0.02};
    object.angular_velocity = 0.6;
    c.objects.push_back(object);
    c.validate();
    return c;
}

void properties_and_impulses(BodyShape shape) {
    auto c = scene(shape);
    check(Config<2>::parse(c.json()).json() == c.json(), "dynamic configuration round trip");
    const SceneBoundaries<2> boundaries(c);
    auto body = boundaries.bodies()[1];
    const auto &object = c.objects[0];
    const double area = shape == BodyShape::Circle ? std::acos(-1.0)*object.radius*object.radius :
                        object.size.x()*object.size.y();
    near(body.mass, object.density*area*c.slice_depth, "physical extruded mass");
    const double inertia = shape == BodyShape::Circle ? 0.5*body.mass*object.radius*object.radius :
                           body.mass*(object.size.x()*object.size.x()+object.size.y()*object.size.y())/12;
    near(body.inertia, inertia, "physical center inertia");

    // Changing depth/density scales mass and inertia, but not effective V_b.
    c.slice_depth *= 2;
    c.objects[0].density *= 3;
    const SceneBoundaries<2> heavier(c);
    near(heavier.bodies()[1].mass, 6*body.mass, "mass scaling");
    near(heavier.bodies()[1].inertia, 6*body.inertia, "inertia scaling");
    check(heavier.samples().volume == boundaries.samples().volume, "weights independent of rigid mass");
    auto bad = c;
    bad.objects[0].density = std::numeric_limits<double>::denorm_min();
    bool rejected = false;
    try { bad.validate(); } catch (const std::exception &) { rejected = true; }
    check(rejected, "unrepresentable inertia rejected");

    // Independent impulse mechanics, including conversion from a shifted origin.
    const auto before = body;
    BodyPressureReaction<2> d, v;
    d.origin = body.position + Vec2(0.1, 0);
    v.origin = body.position;
    d.iterations.linear = {0, 0.2};
    d.iterations.angular = 0.03;
    v.warm_start.linear = {-0.1, 0};
    const double dt = 0.01;
    BulletRigidWorld world(scene(shape), {boundaries.bodies()[0], before});
    PressureReactions<2> density, divergence;
    density.reset({boundaries.bodies()[0], before});
    divergence.reset({boundaries.bodies()[0], before});
    density.bodies[1] = d;
    divergence.bodies[1] = v;
    world.apply_pressure(density, divergence);
    RigidContactStats<2> contact;
    world.step(dt, contact);
    body = world.snapshot()[1];
    const Vec2 velocity = before.linear_velocity + Vec2(0, -dt) + Vec2(-0.1, 0.2)/before.mass;
    near((body.linear_velocity-velocity).norm(), 0, "gravity and pressure velocity response");
    near(body.angular_velocity, before.angular_velocity+0.05/before.inertia, "angular impulse response");
    near((body.position-before.position-dt*velocity).norm(), 0, "corrected velocity advances pose");
    near(body.angle, before.angle+dt*body.angular_velocity, "corrected spin advances angle");
}

double dry_motion(BodyShape shape, double dt, const Vec2 &gravity) {
    auto c = scene(shape);
    c.block = {{0.05, 0.05}, {0.15, 0.15}};
    c.initial_dt = c.max_dt = dt;
    c.duration = 0.02;
    c.gravity = gravity;
    Simulation<2> sim(c);
    const auto initial = sim.rigid_bodies()[1];
    while (!sim.finished()) sim.step();
    const auto &body = sim.rigid_bodies()[1];

    // Semi-implicit Euler has a known discrete free-fall solution at fixed dt.
    // Verify gravity once, constant spin, and the absence of dry fluid reactions.
    const Vec2 velocity = initial.linear_velocity + c.duration*gravity;
    const Vec2 position = initial.position + c.duration*initial.linear_velocity +
                         0.5*gravity*(c.duration*c.duration+c.duration*dt);
    near((body.linear_velocity-velocity).norm(), 0, "dry gravity applied once");
    near((body.position-position).norm(), 0, "discrete free fall");
    near(body.angle, initial.angle+c.duration*initial.angular_velocity, "dry constant spin");
    for (const auto *stage : {&sim.stats().density_pressure, &sim.stats().divergence_pressure})
        check(stage->bodies[1].total().applied_pairs == 0, "dry body has no fluid reaction");
    const Vec2 analytic = initial.position+c.duration*initial.linear_velocity+0.5*c.duration*c.duration*gravity;
    return (body.position-analytic).norm();
}

struct Momentum { Vec2 linear{0, 0}; double angular = 0; };
Momentum combined_momentum(const Simulation<2> &sim) {
    Momentum result;
    const auto &fluid = sim.particles();
    for (std::size_t i = 0; i < fluid.position.size(); ++i) {
        const Vec2 impulse = sim.config().mass()*fluid.velocity[i];
        result.linear += impulse;
        result.angular += cross2(fluid.position[i], impulse);
    }
    for (const auto &body : sim.rigid_bodies()) {
        if (body.motion != BodyMotion::Dynamic) continue;
        result.linear += body.mass*body.linear_velocity;
        result.angular += cross2(body.position, body.mass*body.linear_velocity) + body.inertia*body.angular_velocity;
    }
    return result;
}

void fresh_end_fields(const Simulation<2> &sim) {
    const auto &p = sim.particles();
    const auto &boundary = sim.boundaries();
    const auto &c = sim.config();
    CubicSpline2D kernel(c.support_radius);
    // Independent all-pairs rates use the FINAL body pose and FINAL velocities.
    // Reactions were computed earlier; stale solve geometry would fail this check.
    for (std::size_t i = 0; i < p.position.size(); ++i) {
        double density = 0, rate = 0;
        for (std::size_t j = 0; j < p.position.size(); ++j) {
            density += c.particle_volume()*kernel.value((p.position[i]-p.position[j]).norm());
            rate += c.particle_volume()*(p.velocity[i]-p.velocity[j]).dot(kernel.gradient(p.position[i]-p.position[j]));
        }
        for (std::size_t b = 0; b < boundary.position.size(); ++b) {
            density += boundary.volume[b]*kernel.value((p.position[i]-boundary.position[b]).norm());
            rate += boundary.volume[b]*(p.velocity[i]-boundary.velocity[b]).dot(kernel.gradient(p.position[i]-boundary.position[b]));
        }
        near(p.density_ratio[i], density, "fresh final density");
        near(p.density_rate[i], rate, "fresh final relative rate");
    }
}

void coupled_budget(BodyShape shape, bool divergence) {
    auto c = scene(shape);
    c.divergence_correction = divergence;
    Simulation<2> sim(c);
    for (std::size_t i = 0; i < sim.particles().position.size(); ++i)
        sim.particles().velocity[i] = Vec2(0.01, -0.01) - 0.4*(sim.particles().position[i]-Vec2(0.5, 0.5));
    double applied_impulse = 0, angular_response = 0;
    while (!sim.finished()) {
        const auto before = combined_momentum(sim);
        const auto old_body = sim.rigid_bodies()[1];
        double gravity_angular = cross2(old_body.position, old_body.mass*c.gravity);
        for (const auto &x : sim.particles().position)
            gravity_angular += cross2(x, c.mass()*c.gravity);
        sim.step();
        const double dt = sim.stats().dt;
        const auto after = combined_momentum(sim);

        // Body+fluid internal reactions cancel. Include fixed tank pressure as an
        // external impulse; this fixture deliberately avoids geometric contacts.
        Vec2 wall_impulse = Vec2::Zero();
        double wall_angular = 0;
        for (const auto *stage : {&sim.stats().density_pressure, &sim.stats().divergence_pressure}) {
            const auto &tank = stage->bodies[0];
            wall_impulse += tank.total().linear;
            wall_angular += tank.total().angular + cross2(tank.origin, tank.total().linear);
        }
        const double mass = c.mass()*sim.particles().position.size()+old_body.mass;
        near((after.linear-before.linear-dt*mass*c.gravity+wall_impulse).norm(), 0, "coupled linear budget");
        near(after.angular-before.angular-dt*gravity_angular+wall_angular, 0, "coupled angular budget");
        check(sim.stats().wall_contacts == 0, "contact-free coupling fixture");

        // Independently relate the recorded impulse to the observed body response.
        const auto &d = sim.stats().density_pressure.bodies[1];
        const auto &v = sim.stats().divergence_pressure.bodies[1];
        const Vec2 impulse = d.total().linear+v.total().linear;
        const auto &body = sim.rigid_bodies()[1];
        near((body.mass*(body.linear_velocity-old_body.linear_velocity-dt*c.gravity)-impulse).norm(), 0,
             "observed body response consumes both ledgers once");
        near(body.inertia*(body.angular_velocity-old_body.angular_velocity),
             d.total().angular+v.total().angular, "observed angular response");
        applied_impulse += impulse.norm();
        angular_response += std::abs(body.angular_velocity-old_body.angular_velocity);
        if (!divergence) check(v.total().applied_pairs == 0, "disabled stage contributes no body impulse");
    }
    std::cout << (shape == BodyShape::Circle ? "circle" : "rectangle")
              << " divergence=" << divergence << " accumulated body impulse=" << applied_impulse
              << " angular response=" << angular_response << '\n';
    // With divergence disabled, this initially under-dense fixture may have no
    // active density constraint at the body yet. Zero reaction is correct there.
    if (divergence)
        check(applied_impulse > 1e-10, "fluid really influences dynamic velocity");
    if (shape == BodyShape::Rectangle && divergence)
        check(angular_response > 1e-10, "asymmetric rectangle pressure changes spin");
    fresh_end_fields(sim);

    // Combined diagnostics include body spin energy and use the same world origin.
    const auto values = diagnostics(sim, 0.0);
    const auto total = combined_momentum(sim);
    near(values.at("coupled_momentum_x"), total.linear.x(), "recorded coupled momentum");
    near(values.at("coupled_angular_momentum"), total.angular, "recorded coupled angular momentum");
}

void recording_and_timestep() {
    auto c = scene(BodyShape::Rectangle);
    c.block = {{0.05, 0.05}, {0.15, 0.15}};
    c.frame_interval = 0.001;
    Simulation<2> sim(c);
    const auto path = std::filesystem::temp_directory_path() /
        ("apple_dynamic_"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    Json summary;
    {
        Recorder<2> recorder(path, sim);
        recorder.record(sim);
        while (!sim.finished()) { sim.step(); recorder.record(sim); }
        summary = recorder.finish(sim);
    }

    // Geometry remains in config; every frame stores the actual dynamic state.
    const auto frame = read_frame<2>(path / "frames/frame_000004.csv", sim.time());
    check(frame.bodies[1].position == sim.rigid_bodies()[1].position, "dynamic pose replay");
    check(frame.bodies[1].linear_velocity == sim.rigid_bodies()[1].linear_velocity, "dynamic velocity replay");
    Json metadata;
    std::ifstream(path / "metadata.json") >> metadata;
    near(metadata.at("bodies").at(1).at("mass"), sim.rigid_bodies()[1].mass, "recorded physical mass");
    const auto values = diagnostics(sim, 0.0);
    near(summary.at("final_coupled_energy"), values.at("coupled_total_energy"), "coupled summary reference");
    std::filesystem::remove_all(path);

    // Dynamic rotating corners and body gravity enter the same timestep bounds.
    auto bodies = sim.rigid_bodies();
    bodies[1].angular_velocity = 100;
    c.adaptive = true;
    const double dt = choose_timestep(c, sim.particles(), 0, c.initial_dt, 0, bodies);
    check(dt <= c.cfl*c.spacing/(100*0.5*bodies[1].size.norm()), "dynamic surface CFL");
}
} // namespace

int main() {
    try {
        for (auto shape : {BodyShape::Circle, BodyShape::Rectangle}) {
            properties_and_impulses(shape);
            const double error = dry_motion(shape, 0.001, {0, -9.81});
            const double refined = dry_motion(shape, 0.0005, {0, -9.81});
            near(refined/error, 0.5, "free-fall timestep refinement");
            near(dry_motion(shape, 0.001, Vec2::Zero()), 0, "zero-force uniform motion");
            for (bool divergence : {true, false}) coupled_budget(shape, divergence);
        }
        recording_and_timestep();
        std::cout << "Dynamic mass/inertia, integration, two-way budgets and recording passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
