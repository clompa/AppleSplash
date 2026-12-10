// Tests of the 3D (D = 3) scene, configuration, simulation and recording.
// The dimension-generic pieces (kernel, neighbour grid, boundary volume, tank clamp)
// are also tested for D = 3 in physics.cpp.
#include "boundary_sampling.h"
#include "output.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <tuple>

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

/** Small resting 3D tank: 0.2 x 0.3 x 0.2 m with 10 cm of water at 2.5 cm spacing,
 * i.e. 8 x 4 x 8 = 256 particles. 3D defaults: support 2 spacings, offset 0.6. */
Json small_tank(double duration) {
    return {{"dimension", 3},
            {"scene", {{"tank", {{"min", {0, 0, 0}}, {"max", {0.2, 0.3, 0.2}}}},
                       {"fluid_block", {{"min", {0, 0, 0}}, {"max", {0.2, 0.1, 0.2}}}}}},
            {"fluid", {{"rest_density", 1000}, {"gravity", {0, -9.81, 0}}}},
            {"sampling", {{"particle_spacing", 0.025}, {"expected_particle_count", 256}}},
            {"kernel", {{"type", "cubic_spline_3d"}}},
            {"boundaries", {{"sample_spacing", 0.025}}},
            {"time", {{"duration", duration}, {"initial_dt", 0.001}, {"max_dt", 0.001},
                      {"adaptive", false}}},
            {"output", {{"frame_interval", 0.001}}}};
}

void tank_sampling_test() {
    const Vec3 size(0.3, 0.5, 0.2);
    const double spacing = 0.025, offset = 0.6 * spacing;
    const auto samples = sample_tank_surface(size, spacing, offset);

    // Grid coordinates per axis, as documented: ceil(length / spacing) intervals.
    auto levels = [&](double length) { return std::ceil(length / spacing) + 1; };
    const double nx = levels(size.x() + 2 * offset), ny = levels(size.y() + offset),
                 nz = levels(size.z() + 2 * offset);
    const double expected = nx * nz + 2 * (ny - 1) * nz + 2 * (ny - 1) * (nx - 2);
    check(samples.size() == static_cast<std::size_t>(expected), "3D tank sample count");

    std::set<std::tuple<double, double, double>> unique;
    std::set<double> xs, ys, zs;
    for (const auto &p : samples) {
        unique.insert({p.x(), p.y(), p.z()});
        xs.insert(p.x());
        ys.insert(p.y());
        zs.insert(p.z());
        const bool floor = p.y() == -offset;
        const bool x_wall = p.x() == -offset || p.x() == size.x() + offset;
        const bool z_wall = p.z() == -offset || p.z() == size.z() + offset;
        check(floor || x_wall || z_wall, "every 3D tank sample lies on one of the five faces");
        check(p.x() >= -offset && p.x() <= size.x() + offset && p.y() >= -offset &&
                  p.y() <= size.y() && p.z() >= -offset && p.z() <= size.z() + offset,
              "3D tank samples stay within the outer tank faces");
    }
    check(unique.size() == samples.size(), "no duplicated edge or corner samples");
    check(*ys.rbegin() == size.y(), "walls reach exactly the rim; the top is open");
    for (const auto *axis : {&xs, &ys, &zs})
        for (auto it = std::next(axis->begin()); it != axis->end(); ++it)
            check(*it - *std::prev(it) <= spacing * (1 + 1e-12), "grid steps do not exceed spacing");

    // A slice at an interior z grid line is exactly the 2D tank layout in (x, y).
    const double z = *std::next(zs.begin(), 3);
    Positions2 slice;
    for (const auto &p : samples)
        if (p.z() == z)
            slice.emplace_back(p.x(), p.y());
    auto planar = sample_tank_surface(Vec2(size.x(), size.y()), spacing, offset);
    auto order = [](const Vec2 &a, const Vec2 &b) {
        return std::tie(a.x(), a.y()) < std::tie(b.x(), b.y());
    };
    std::sort(slice.begin(), slice.end(), order);
    std::sort(planar.begin(), planar.end(), order);
    check(slice == planar, "z slice of the 3D tank equals the 2D tank layout");
}

void rejects(const Json &input, const std::string &message) {
    bool rejected = false;
    try {
        Config<3>::parse(input);
    } catch (const std::exception &) {
        rejected = true;
    }
    check(rejected, message);
}

void config_test() {
    const auto c = Config<3>::parse(small_tank(0.1));
    near(c.support_radius, 2.0 * c.spacing, 1e-15, "3D default support is 2 spacings");
    near(c.boundary_offset_ratio, 0.6, 0.0, "3D default inward offset ratio");
    near(c.relaxation, 0.5, 0.0, "3D default Jacobi relaxation");
    near(Config<2>().relaxation, 0.25, 0.0, "2D default Jacobi relaxation unchanged");
    Json explicit_relaxation = small_tank(0.1);
    explicit_relaxation["solver"]["relaxation"] = 0.3;
    near(Config<3>::parse(explicit_relaxation).relaxation, 0.3, 0.0,
         "an explicit relaxation overrides the 3D default");
    near(c.mass(), 1000 * std::pow(0.025, 3), 1e-15, "3D particle mass is rho0 * spacing^3");
    check(c.particle_count() == 256, "3D lattice count nx * ny * nz");
    const Json j = c.json();
    check(j.at("dimension") == 3 && j.at("kernel").at("type") == "cubic_spline_3d",
          "3D config records its dimension and kernel");
    check(!j.at("fluid").contains("slice_depth"), "3D config has no slice depth");
    check(Config<3>::parse(j).json() == j, "3D resolved config round trip");

    auto with = [&](auto change) {
        Json bad = small_tank(0.1);
        change(bad);
        return bad;
    };
    rejects(with([](Json &b) { b["fluid"]["slice_depth"] = 1.0; }), "slice_depth rejected in 3D");
    rejects(with([](Json &b) {
                b["scene"]["objects"] = Json::array({{{"id", "ball"}, {"shape", "circle"}}});
            }),
            "objects rejected in 3D (not implemented yet)");
    rejects(with([](Json &b) { b["kernel"]["type"] = "cubic_spline_2d"; }), "2D kernel rejected");
    rejects(with([](Json &b) { b["scene"]["tank"]["max"] = {0.2, 0.3}; }),
            "2-component vector rejected in 3D");
    rejects(with([](Json &b) { b.erase("dimension"); }), "config without dimension is 2D");
    bool rejected_as_2d = false;
    try {
        Config<2>::parse(small_tank(0.1));
    } catch (const std::exception &) {
        rejected_as_2d = true;
    }
    check(rejected_as_2d, "3D config is not read as 2D");
}

/** Resting water block filling a 10 x 10 spacing tank, `depth` layers deep. */
Config<3> deep_tank(int depth) {
    Config<3> c;
    c.spacing = c.boundary_spacing = 0.025;
    c.support_radius = 2.0 * c.spacing;
    c.tank.min.setZero();
    c.tank.max = Vec3(10, 2 * depth, 10) * c.spacing;
    c.block.min.setZero();
    c.block.max = Vec3(10, depth, 10) * c.spacing;
    c.validate();
    return c;
}

/** Initial lattice density of the FIRST fluid layer at the default offset 0.6 (step 2c):
 * faces and edges at rest density within 0.1%, corners (three walls overlap) 0.4% over.
 * A settled tank reaches rest density in corners too; this pins down the start state. */
void wall_density_test() {
    const Config<3> c = deep_tank(8);
    const Simulation<3> sim(c);
    const auto &x = sim.particles().position;
    const auto &s = sim.particles().density_ratio;
    double face_min = 2, face_max = 0, edge_min = 2, edge_max = 0, corner = 0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (x[i].y() > 4 * c.spacing)
            continue; // keep the free surface out of reach
        int walls = x[i].y() < c.spacing;
        for (int a : {0, 2})
            walls += (x[i][a] < c.spacing) + (c.tank.max[a] - x[i][a] < c.spacing);
        if (walls == 1) {
            face_min = std::min(face_min, s[i]);
            face_max = std::max(face_max, s[i]);
        } else if (walls == 2) {
            edge_min = std::min(edge_min, s[i]);
            edge_max = std::max(edge_max, s[i]);
        } else if (walls == 3) {
            corner = std::max(corner, s[i]);
        }
    }
    std::cout << "first layer: faces " << face_min << ".." << face_max << ", edges " << edge_min
              << ".." << edge_max << ", corners " << corner << '\n';
    check(face_min > 0.999 && face_max < 1.001, "3D faces start at rest density");
    check(edge_min > 0.999 && edge_max < 1.0015, "3D edges start at rest density");
    check(corner > 1.0 && corner < 1.005, "3D corners start at most 0.5% over-dense");
}

/** 16 layers of water: with the 3D default relaxation every density and divergence
 * solve converges below the iteration cap (with 0.25 this depth hits the cap). */
void deep_water_convergence_test() {
    Config<3> c = deep_tank(16);
    c.duration = 0.06;
    c.max_dt = c.initial_dt = 0.001;
    c.write_frames = false;
    Simulation<3> sim(c);
    int worst = 0;
    double sum = 0;
    while (!sim.finished()) {
        sim.step();
        check(sim.stats().density.converged && sim.stats().divergence.converged,
              "deep 3D water converges every step at time " + std::to_string(sim.time()));
        worst = std::max(worst, sim.stats().density.iterations);
        sum += sim.stats().density.iterations;
    }
    std::cout << "16 layers: density iterations mean " << sum / sim.step_count() << ", max " << worst
              << '\n';
}

/** Water at rest stays at rest, inside the tank, and the pressure on the tank
 * carries its weight (time average after a short start-up). */
void hydrostatic_test() {
    const auto c = Config<3>::parse(small_tank(0.2));
    Simulation<3> sim(c);
    check(sim.particles().position.size() == 256, "3D particle count");
    double initial_max = 0.0;
    for (double s : sim.particles().density_ratio)
        initial_max = std::max(initial_max, s);
    check(initial_max < 1.01, "initial 3D lattice is not over-compressed at the walls");

    const double initial_energy = sim.kinetic_energy() + sim.potential_energy();
    auto center_height = [&] {
        double sum = 0.0;
        for (const auto &x : sim.particles().position)
            sum += x.y();
        return sum / sim.particles().position.size();
    };
    const double initial_height = center_height();
    const double weight = 256 * c.mass() * 9.81;
    double impulse_y = 0.0, averaged_time = 0.0;
    while (!sim.finished()) {
        sim.step();
        check(sim.stats().density.converged && sim.stats().divergence.converged,
              "3D projections converge");
        if (sim.time() > 0.05) {
            for (const auto *stage : {&sim.stats().density_pressure, &sim.stats().divergence_pressure})
                impulse_y += stage->bodies.at(0).total().linear.y();
            averaged_time += sim.stats().dt;
        }
    }
    for (const auto &x : sim.particles().position)
        check(c.tank.contains(x), "3D particles stay inside the tank");
    near(sim.kinetic_energy() + sim.potential_energy(), initial_energy, 0.01 * initial_energy,
         "3D resting tank conserves energy within 1%");
    // "At rest": the water settles by far less than a particle spacing. Without viscosity
    // a small irregular motion remains (about 0.5% of the energy, as in 2D).
    near(center_height(), initial_height, 0.1 * c.spacing, "3D water stays at rest");
    check(sim.kinetic_energy() < 0.02 * initial_energy, "3D residual motion stays small");
    near(-impulse_y / averaged_time, weight, 0.01 * weight,
         "pressure on the 3D tank carries the water weight");
}

void recording_test() {
    const auto dir = std::filesystem::temp_directory_path() / "apple_three_d_recording";
    std::filesystem::remove_all(dir);
    {
        Simulation<3> sim(Config<3>::parse(small_tank(0.002)));
        const Positions3 initial = sim.particles().position;
        Recorder<3> recorder(dir, sim);
        recorder.record(sim);
        while (!sim.finished()) {
            sim.step();
            recorder.record(sim);
        }
        check(recorder.finish(sim).at("status") == "completed", "3D run completes");

        std::ifstream frame_file(dir / "frames/frame_000000.csv");
        std::string header;
        std::getline(frame_file, header);
        check(header.rfind("id,x,y,z,vx,vy,vz,density,", 0) == 0, "3D frame header has z columns");
        const auto frame = read_frame<3>(dir / "frames/frame_000000.csv", 0.0);
        check(frame.position == initial, "3D frame stores exact initial positions");
        check(frame.bodies.empty(), "tank-only frame has no body file");
    }
    std::ifstream diagnostics(dir / "diagnostics.csv");
    std::string columns;
    std::getline(diagnostics, columns);
    for (const auto *key : {"center_z", "momentum_z", "contact_impulse_z",
                            "contact_world_angular_impulse_z"})
        check(columns.find(key) != std::string::npos, std::string("3D diagnostics column ") + key);
    check(config_dimension(dir / "config.json") == 3, "recorded config is 3D");
    Config<3>::load(dir / "config.json"); // the recorded config can be rerun
    Json metadata;
    std::ifstream(dir / "metadata.json") >> metadata;
    check(metadata.contains("represented_volume"), "3D metadata states represented volume");
    std::filesystem::remove_all(dir);
}
} // namespace

int main() {
    try {
        tank_sampling_test();
        config_test();
        wall_density_test();
        deep_water_convergence_test();
        hydrostatic_test();
        recording_test();
    } catch (const std::exception &e) {
        std::cerr << "FAIL: " << e.what() << '\n';
        return 1;
    }
    std::cout << "All 3D checks passed\n";
    return 0;
}
