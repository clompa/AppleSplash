#include "output.h"
#include "boundary_volume.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const std::string &message) {
    if (!condition)
        throw std::runtime_error(message);
}
void near(double actual, double expected, double tolerance, const std::string &message) {
    check(std::abs(actual - expected) <= tolerance,
          message + ": actual=" + std::to_string(actual) + " expected=" + std::to_string(expected));
}
Config<2> small() {
    Config<2> c;
    c.spacing = 0.025;
    c.boundary_spacing = 0.025;
    c.support_radius = 0.1;
    c.tank = {{0, 0}, {1, 1}};
    c.block = {{0, 0}, {0.25, 0.4}};
    c.duration = 0.1;
    return c;
}
/** Two test points inside the support, in D dimensions (the 2D ones are unchanged). */
template <int D> std::vector<Vec<D>> kernel_test_points() {
    if constexpr (D == 2)
        return {Vec2(0.01, 0.02), Vec2(0.07, -0.04)};
    else
        return {Vec3(0.01, 0.02, -0.03), Vec3(0.07, -0.04, 0.02)};
}

template <int D> void kernel_test() {
    const std::string name = std::to_string(D) + "D kernel: ";
    CubicSpline<D> k(0.12);
    // Radial integral of W over the whole space: shell measure 2*pi*r dr (2D), 4*pi*r² dr (3D).
    double integral = 0.0;
    const int bins = 10000;
    const double dr = k.radius() / bins;
    const double pi = std::acos(-1.0);
    for (int i = 0; i < bins; ++i) {
        const double r = (i + 0.5) * dr;
        const double shell = D == 2 ? 2 * pi * r : 4 * pi * r * r;
        integral += shell * k.value(r) * dr;
    }
    near(integral, 1.0, 1e-7, name + "integrates to one");
    near(k.value(k.radius()), 0.0, 0.0, name + "compact support");
    near(k.gradient(Vec<D>::Zero()).norm(), 0.0, 0.0, name + "finite self gradient");
    for (const Vec<D> &x : kernel_test_points<D>()) {
        Vec<D> numerical;
        for (int axis = 0; axis < D; ++axis) {
            Vec<D> d = Vec<D>::Zero();
            d[axis] = 1e-7;
            numerical[axis] = (k.value((x + d).norm()) - k.value((x - d).norm())) / (2e-7);
        }
        near((numerical - k.gradient(x)).norm(), 0.0, 1e-5, name + "gradient finite difference");
        near((k.gradient(x) + k.gradient(-x)).norm(), 0.0, 1e-12, name + "gradient antisymmetry");
    }
}

template <int D> void neighbors_test() {
    const std::string name = std::to_string(D) + "D grid: ";
    std::mt19937 random(42);
    std::uniform_real_distribution<double> uniform(-0.5, 0.5);
    // Enough random points for every query to find several neighbours.
    const int count = D == 2 ? 150 : 1500;
    Positions<D> x;
    for (int i = 0; i < count; ++i) {
        Vec<D> p;
        for (int axis = 0; axis < D; ++axis)
            p[axis] = uniform(random);
        x.push_back(p);
    }
    // A pair at exactly the cutoff distance: strict "< radius" must exclude it.
    x.push_back(Vec<D>::Zero());
    x.push_back(0.1 * Vec<D>::Unit(0));
    NeighborGrid<D> grid(0.1);
    grid.build(x);
    std::size_t pairs = 0;
    for (const auto &p : x) {
        auto actual = grid.query(p, x);
        std::sort(actual.begin(), actual.end());
        std::vector<std::size_t> expected;
        for (std::size_t j = 0; j < x.size(); ++j)
            if ((p - x[j]).squaredNorm() < 0.1 * 0.1)
                expected.push_back(j);
        check(actual == expected, name + "matches brute force including negative cells");
        pairs += actual.size();
    }
    check(pairs > 2 * x.size(), name + "test points actually have neighbours");
}
void config_test() {
    Config<2> c = small();
    const auto loaded = Config<2>::parse(c.json());
    check(loaded.lattice_size() == 160, "derived lattice count");
    near(loaded.mass() * 160, c.rest_density * 0.25 * 0.4, 1e-10, "slice mass");
    auto reject = [](const Json &j) {
        bool rejected = false;
        try {
            Config<2>::parse(j);
        } catch (const std::exception &) {
            rejected = true;
        }
        check(rejected, "invalid config rejected");
    };
    auto j = c.json();
    j["solver"]["densitty_tolerance"] = 0.1;
    reject(j);
    j = c.json();
    j["sampling"]["expected_particle_count"] = 1;
    reject(j);
    j = c.json();
    j["sampling"]["particle_spacing"] = 0;
    reject(j);
    j = c.json();
    j["time"]["min_dt"] = 0.1;
    reject(j);

    // The "dimension" key: always written, missing means 2D, anything else is refused.
    // Check the REASON of each rejection, not only that some error occurred.
    auto reject_because = [](const Json &j, const std::string &reason) {
        std::string message;
        try {
            Config<2>::parse(j);
        } catch (const std::exception &e) {
            message = e.what();
        }
        check(message.find(reason) != std::string::npos,
              "expected rejection containing '" + reason + "', got '" + message + "'");
    };
    check(c.json().at("dimension") == 2, "json records the dimension");
    check(Config<2>::parse(c.json()).json() == c.json(), "json round trip including dimension");
    j = c.json();
    j.erase("dimension");
    check(Config<2>::parse(j).json() == c.json(), "a config without dimension is 2D");
    j = c.json();
    j["dimension"] = 3;
    reject_because(j, "dimension 3");
    for (const Json &not_an_integer : {Json(2.0), Json("2")}) {
        j = c.json();
        j["dimension"] = not_an_integer;
        reject_because(j, "integer 2 or 3");
    }
    j = c.json();
    j["scene"]["tank"]["max"] = Json::array({1.0, 1.0, 1.0});
    reject_because(j, "2-component vector");
    j = c.json();
    j["kernel"]["type"] = "cubic_spline_3d";
    reject_because(j, "cubic_spline_2d");
    check(c.particle_volume() == c.spacing * c.spacing, "2D particle volume is spacing squared");

    // Defaults used when a config omits these keys: the historical 2D values, exactly.
    // The regression configs always set them, so only this test guards the defaults.
    const Config<2> defaults;
    check(defaults.tank.min == Vec2(0.0, 0.0) && defaults.tank.max == Vec2(2.0, 1.0),
          "default tank");
    check(defaults.block.min == Vec2(0.0, 0.0) && defaults.block.max == Vec2(0.5, 0.6),
          "default fluid block");
    check(defaults.gravity == Vec2(0.0, -9.81) && !std::signbit(defaults.gravity.x()),
          "default gravity is (+0, -9.81), without a negative zero");
    check(defaults.initial_velocity == Vec2::Zero(), "default initial velocity");
}
void boundary_ownership_test() {
    auto c = small();
    // A translated tank distinguishes the local frame from world coordinates.
    const Vec2 offset(1.25, -0.75);
    c.tank.min += offset;
    c.tank.max += offset;
    c.block.min += offset;
    c.block.max += offset;
    Simulation<2> sim(c);
    const auto &samples = sim.boundaries();
    const auto &bodies = sim.rigid_bodies();
    check(bodies.size() == 1 && bodies[0].motion == BodyMotion::Static,
          "tank assembly is one static body");
    near((bodies[0].position - c.tank.min).norm(), 0.0, 0.0, "tank body origin");
    near(bodies[0].angle, 0.0, 0.0, "tank body orientation");
    const auto count = samples.position.size();
    check(count > 0 && samples.local_position.size() == count &&
              samples.velocity.size() == count && samples.volume.size() == count &&
              samples.body_id.size() == count,
          "sample arrays share stable indices");
    for (std::size_t i = 0; i < count; ++i) {
        check(samples.body_id[i] == 0, "sample owner refers to tank body");
        near((samples.position[i] - bodies[0].position - samples.local_position[i]).norm(),
             0.0, 1e-14, "static sample local/world relation");
        near(samples.velocity[i].norm(), 0.0, 0.0, "stationary sample velocity");
        check(std::isfinite(samples.volume[i]) && samples.volume[i] > 0.0,
              "effective boundary volume is positive and finite");
    }
    const auto original = samples;
    sim.step();
    for (std::size_t i = 0; i < count; ++i) {
        near((samples.position[i] - original.position[i]).norm(), 0.0, 0.0,
             "stepping preserves static world samples and order");
        near((samples.local_position[i] - original.local_position[i]).norm(), 0.0, 0.0,
             "stepping preserves body-local samples");
        near(samples.velocity[i].norm(), 0.0, 0.0, "stepping preserves zero wall velocity");
    }
    near((bodies[0].position - c.tank.min).norm(), 0.0, 0.0,
         "stepping preserves static body pose");
}
void freefall_test() {
    auto c = small();
    c.block = {{0.3, 0.4}, {0.55, 0.65}};
    c.duration = 0.01;
    c.initial_velocity = {0.2, 0.1};
    Simulation<2> sim(c);
    const Positions2 initial = sim.particles().position;
    while (!sim.finished())
        sim.step();
    const double t = sim.time(), dt = c.initial_dt;
    for (std::size_t i = 0; i < initial.size(); ++i) {
        near((sim.particles().velocity[i] - (c.initial_velocity + t * c.gravity)).norm(), 0.0,
             1e-10, "uniform free-fall velocity");
        const Vec2 expected = initial[i] + t * c.initial_velocity + 0.5 * t * (t + dt) * c.gravity;
        near((sim.particles().position[i] - expected).norm(), 0.0, 1e-10,
             "semi-implicit free-fall position");
        near(sim.particles().divergence[i], 0.0, 1e-9, "uniform translation has zero divergence");
    }
}
void projection_test() {
    auto c = small();
    c.block = {{0.3, 0.3}, {0.7, 0.7}};
    c.gravity.setZero();
    // Accumulated-pressure release takes more iterations than the old one-way corrections.
    // Keep the original residual tolerance while allowing the compressed-block solve to finish.
    c.max_iterations = 2000;
    Simulation<2> sim(c);
    Vec2 momentum_before = Vec2::Zero();
    for (std::size_t i = 0; i < sim.particles().position.size(); ++i) {
        sim.particles().velocity[i] = -2.0 * (sim.particles().position[i] - Vec2(0.5, 0.5));
        momentum_before += sim.particles().velocity[i];
    }
    auto d = sim.project_divergence(c.initial_dt);
    check(d.initial_mean > c.divergence_tolerance * 10, "compression test starts nontrivially");
    check(d.converged && d.final_mean < d.initial_mean * 0.1,
          "divergence projection reduces compression");
    Vec2 momentum_after = Vec2::Zero();
    for (const auto &v : sim.particles().velocity)
        momentum_after += v;
    near((momentum_after - momentum_before).norm(), 0.0, 1e-10,
         "fluid pair corrections conserve momentum");
    Simulation<2> density_sim(c);
    for (auto &x : density_sim.particles().position)
        x = Vec2(0.5, 0.5) + 0.98 * (x - Vec2(0.5, 0.5));
    density_sim.refresh_geometry();
    auto s = density_sim.project_density(c.initial_dt);
    check(s.initial_mean > c.density_tolerance, "density test starts compressed");
    check(s.converged && s.final_mean < s.initial_mean * 0.1,
          "density projection reduces predicted compression");
    c.max_iterations = 1;
    c.min_density_iterations = 1;
    c.min_divergence_iterations = 1;
    Simulation<2> limited(c);
    for (std::size_t i = 0; i < limited.particles().position.size(); ++i)
        limited.particles().velocity[i] = -2.0 * (limited.particles().position[i] - Vec2(0.5, 0.5));
    const auto capped = limited.project_divergence(c.initial_dt);
    check(!capped.converged && capped.iterations == 1,
          "iteration cap reports failure instead of claiming convergence");
}
void dam_and_recording_test() {
    auto c = small();
    c.duration = 0.2;
    Simulation<2> sim(c);
    double max_penetration = 0.0;
    while (!sim.finished()) {
        sim.step();
        check(sim.stats().density.converged && sim.stats().divergence.converged,
              "dam projections converge");
        max_penetration = std::max(max_penetration,
                                   diagnostics(sim, 0.0).at("wall_penetration_max").get<double>());
    }
    near(max_penetration, 0.0, 1e-12,
         "wall constraints prevent penetration without position clipping");
    const auto dir = std::filesystem::temp_directory_path() /
                     ("apple_test_" +
                      std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    {
        Recorder<2> recorder(std::filesystem::path(dir.string() + "/"), sim);
        recorder.record(sim);
        recorder.finish(sim);
        auto f = read_frame<2>(dir / "frames/frame_000000.csv", sim.time());
        check(f.position.size() == sim.particles().position.size(), "frame round trip count");
        near((f.position[0] - sim.particles().position[0]).norm(), 0.0, 1e-14,
             "frame round trip precision");
        bool rejected = false;
        try {
            Recorder<2> duplicate(dir, sim);
        } catch (const std::exception &) {
            rejected = true;
        }
        check(rejected, "refuse overwriting an existing run");
    }
    std::filesystem::remove_all(dir);
}
void finite_wall_test() {
    auto c = small();
    c.tank = {{0, 0}, {1, 1}};
    c.block = {{0.9, 0.8}, {0.95, 0.85}};
    c.gravity.setZero();
    c.initial_dt = 0.001;
    Simulation<2> spill(c);
    for (auto &x : spill.particles().position)
        x.y() += 0.3;
    for (auto &v : spill.particles().velocity)
        v = {100, 0};
    spill.refresh_geometry();
    spill.step();
    check(spill.particles().position[0].x() > 1.0, "above-rim particles can leave the tank");
    near(spill.stats().wall_crossing_depth, 0.0, 1e-12, "spilling is not wall penetration");
    Simulation<2> hit(c);
    for (auto &v : hit.particles().velocity)
        v = {100, 0};
    hit.refresh_geometry();
    hit.step();
    for (const auto &x : hit.particles().position)
        check(x.x() <= 1.0 + 1e-12, "finite wall stops crossing below rim");
}
// The tank clamp walls are a list built by tank_walls<D>. The order of that list is
// the order in which walls are constrained, so in 2D it must stay the historical
// floor, left, right; in 3D the two extra z walls are appended and the top stays open.
void tank_walls_test() {
    auto same = [](const TankWall &w, int axis, double coordinate, int inside) {
        return w.axis == axis && w.coordinate == coordinate && w.inside == inside;
    };
    Box<2> tank2{{-0.1, 0.2}, {1.3, 2.4}};
    auto walls2 = tank_walls<2>(tank2);
    check(walls2.size() == 3, "2D tank has three clamp walls");
    check(same(walls2[0], 1, 0.2, +1), "2D wall 0 is the floor");
    check(same(walls2[1], 0, -0.1, +1), "2D wall 1 is the left wall");
    check(same(walls2[2], 0, 1.3, -1), "2D wall 2 is the right wall");

    Box<3> tank3{{-0.1, 0.2, -0.7}, {1.3, 2.4, 0.5}};
    auto walls3 = tank_walls<3>(tank3);
    check(walls3.size() == 5, "3D tank has five clamp walls");
    check(same(walls3[0], 1, 0.2, +1), "3D wall 0 is the floor");
    check(same(walls3[1], 0, -0.1, +1), "3D wall 1 is x min");
    check(same(walls3[2], 0, 1.3, -1), "3D wall 2 is x max");
    check(same(walls3[3], 2, -0.7, +1), "3D wall 3 is z min");
    check(same(walls3[4], 2, 0.5, -1), "3D wall 4 is z max");
    int vertical = 0;
    for (const auto &w : walls3)
        vertical += w.axis == 1 ? 1 : 0;
    check(vertical == 1, "3D tank top is open: the floor is the only wall normal to y");
}

// Tank clamp on a single particle in the unit tank [0,1]^D, called directly (no SPH):
// the swept constraint before advection, then the actual move and the crossing check.
template <int D> Config<D> unit_tank() {
    Config<D> c;
    c.tank.min.setZero();
    c.tank.max.setOnes();
    c.spacing = 0.02;
    return c;
}
template <int D>
Vec<D> clamp_and_move(const Config<D> &c, Particles<D> &p, StepStats<D> &stats, double dt) {
    TankBoundaries<D> walls(c);
    walls.reset_contacts(p.position.size());
    walls.constrain_velocity(p, dt, true, stats);
    const Vec<D> next = p.position[0] + dt * p.velocity[0];
    walls.check_crossing(0, p.position[0], next, stats);
    return next;
}
template <int D> Particles<D> one_particle(const Vec<D> &x, const Vec<D> &v) {
    Particles<D> p;
    p.position = {x};
    p.velocity = {v};
    return p;
}
template <int D> bool inside_tank(const Config<D> &c, const Vec<D> &x) {
    return (x.array() >= c.tank.min.array() - 1e-12).all() &&
           (x.array() <= c.tank.max.array() + 1e-12).all();
}

void tank_clamp_3d_test() {
    const auto c = unit_tank<3>();
    const double dt = 0.01;
    {
        // Fresh 3D statistics must start at an exact zero vector (Eigen does not zero by default).
        StepStats<3> fresh;
        check(fresh.contact_world_angular_impulse == Vec3::Zero() &&
                  fresh.contact_impulse == Vec3::Zero(),
              "3D step statistics start at zero");
        check(Impulse<3>{}.angular == Vec3::Zero(), "3D pressure impulse starts at zero");
    }
    {
        // Heading into the z-max wall at 10 m/s from 5 cm away: the normal velocity is
        // capped to 0.05 / 0.01 = 5 m/s so it stops on the wall; x and y are untouched.
        StepStats<3> stats;
        const Vec3 x0(0.5, 0.5, 0.95), v0(1.0, 0.0, 10.0);
        auto p = one_particle<3>(x0, v0);
        const Vec3 next = clamp_and_move(c, p, stats, dt);
        near(p.velocity[0].z(), 5.0, 1e-9, "3D z-max wall caps the normal velocity");
        check(p.velocity[0].x() == 1.0 && p.velocity[0].y() == 0.0,
              "3D wall is frictionless: tangential velocity unchanged");
        near(next.z(), 1.0, 1e-12, "3D particle stops on the z-max wall");
        check(stats.wall_contacts == 1, "3D wall contact is counted");
        const Vec3 impulse = c.mass() * (p.velocity[0] - v0);
        near((stats.contact_impulse - impulse).norm(), 0.0, 1e-15, "3D contact impulse");
        // Angular impulse about the origin is the VECTOR x0 x J (in 2D it was a scalar).
        near((stats.contact_world_angular_impulse - x0.cross(impulse)).norm(), 0.0, 1e-15,
             "3D contact angular impulse is x cross J");
        check(stats.wall_crossing_depth == 0.0, "3D clamp leaves no crossing");
    }
    {
        // Same motion, but above the rim (y = 1.2 > 1): the finite wall lets it spill.
        StepStats<3> stats;
        const Vec3 v0(0.0, 0.0, 10.0);
        auto p = one_particle<3>(Vec3(0.5, 1.2, 0.95), v0);
        const Vec3 next = clamp_and_move(c, p, stats, dt);
        check(p.velocity[0] == v0 && next.z() > 1.0, "3D above-rim particle spills over");
        check(stats.wall_contacts == 0 && stats.wall_crossing_depth == 0.0,
              "3D spilling is neither contact nor penetration");
    }
}

// Corner: the particle aims at the edge where two walls meet. Walls are processed in
// list order; the EARLIER wall first sees a hit point beyond the later wall (outside
// its finite extent) and ignores it. Only after the later wall has reduced the velocity
// does the second pass find the hit inside the earlier wall and cap it too. With one
// pass the particle would leave through the earlier wall.
// run.cpp chooses Config<2> or Config<3> from the file's "dimension" before parsing.
void config_dimension_test() {
    const auto dir = std::filesystem::temp_directory_path() / "apple_config_dimension_test";
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    auto file = [&](const std::string &name, const std::string &text) {
        const auto path = dir / name;
        std::ofstream(path) << text;
        return path;
    };
    check(config_dimension(file("none.json", "{}")) == 2, "missing dimension means 2D");
    check(config_dimension(file("two.json", R"({"dimension": 2})")) == 2, "dimension 2");
    check(config_dimension(file("three.json", R"({"dimension": 3})")) == 3, "dimension 3");
    for (const auto &[name, text] : {std::pair{"string.json", R"({"dimension": "3"})"},
                                     std::pair{"four.json", R"({"dimension": 4})"}}) {
        bool rejected = false;
        try {
            config_dimension(file(name, text));
        } catch (const std::runtime_error &) {
            rejected = true;
        }
        check(rejected, std::string("invalid dimension rejected: ") + name);
    }
    std::filesystem::remove_all(dir);
}

// Akinci V_b = 1 / sum_k W(x_b - x_k) in D dimensions. An isolated sample has only
// itself as neighbour, so V_b = 1 / W(0); far-apart samples do not interact.
template <int D> void boundary_volume_test() {
    const CubicSpline<D> kernel(0.04);
    Positions<D> samples = {Vec<D>::Zero(), Vec<D>::Constant(1.0)};
    const auto volume = compute_boundary_volumes(samples, kernel);
    check(volume.size() == 2, "one volume per sample");
    for (double v : volume)
        near(v, 1.0 / kernel.value(0.0), 1e-12 / kernel.value(0.0),
             std::to_string(D) + "D isolated sample has V = 1/W(0)");
}

void tank_clamp_corner_test() {
    const double dt = 0.01;
    {
        // 2D, floor (wall 0) and x-max (wall 2). Pass 1: floor hit at x = 1.02 -> ignored;
        // x-max caps vx to 3. Pass 2: floor hit at x = 0.985 -> vy capped to -5.
        const auto c = unit_tank<2>();
        StepStats<2> stats;
        auto p = one_particle<2>(Vec2(0.97, 0.05), Vec2(10.0, -10.0));
        const Vec2 next = clamp_and_move(c, p, stats, dt);
        near(p.velocity[0].x(), 3.0, 1e-9, "2D corner: x-max caps vx");
        near(p.velocity[0].y(), -5.0, 1e-9, "2D corner: second pass caps vy at the floor");
        check(inside_tank(c, next) && stats.wall_crossing_depth == 0.0,
              "2D corner: particle stays in the tank");
    }
    {
        // 3D vertical edge, x-max (wall 2) and z-max (wall 4). Pass 1: x-max hit at
        // z = 1.02 -> ignored; z-max caps vz to 3. Pass 2: x-max hit at z = 0.985 -> vx = 5.
        const auto c = unit_tank<3>();
        StepStats<3> stats;
        auto p = one_particle<3>(Vec3(0.95, 0.5, 0.97), Vec3(10.0, 0.0, 10.0));
        const Vec3 next = clamp_and_move(c, p, stats, dt);
        near(p.velocity[0].x(), 5.0, 1e-9, "3D edge: second pass caps vx at x-max");
        near(p.velocity[0].z(), 3.0, 1e-9, "3D edge: z-max caps vz");
        check(p.velocity[0].y() == 0.0, "3D edge: vertical velocity untouched");
        check(inside_tank(c, next) && stats.wall_crossing_depth == 0.0,
              "3D edge: particle stays in the tank");
    }
}
void roundoff_contact_test() {
    auto c = small();
    c.block = {{0.5, 0.5}, {0.525, 0.525}};
    c.gravity.setZero();
    Simulation<2> sim(c);
    sim.particles().position[0] = {0.5, -1e-12};
    sim.particles().velocity[0] = {0.0, -0.1};
    sim.refresh_geometry();
    sim.step();
    near(sim.particles().position[0].y(), -1e-12, 1e-14,
         "roundoff just outside wall cannot bypass inward velocity constraint");
    check(sim.stats().wall_contacts > 0, "roundoff contact impulse is recorded");
}
void adaptive_test() {
    auto c = small();
    c.adaptive = true;
    c.duration = 0.05;
    Simulation<2> sim(c);
    while (!sim.finished()) {
        sim.step();
        check(sim.stats().dt <= c.max_dt + 1e-12, "adaptive timestep upper bound");
    }
    near(sim.time(), c.duration, 1e-12, "adaptive reaches requested final time");
    c.initial_velocity = {10000, 0};
    c.min_dt = 1e-4;
    Simulation<2> unstable(c);
    bool rejected = false;
    try {
        unstable.step();
    } catch (const std::exception &) {
        rejected = true;
    }
    check(rejected, "adaptive refuses stability bound below minimum");
}
} // namespace
int main() {
    try {
        kernel_test<2>();
        kernel_test<3>();
        neighbors_test<2>();
        neighbors_test<3>();
        config_test();
        boundary_ownership_test();
        freefall_test();
        projection_test();
        dam_and_recording_test();
        finite_wall_test();
        tank_walls_test();
        tank_clamp_3d_test();
        tank_clamp_corner_test();
        config_dimension_test();
        boundary_volume_test<2>();
        boundary_volume_test<3>();
        roundoff_contact_test();
        adaptive_test();
        std::cout << "All physics/configuration/recording checks passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
}
