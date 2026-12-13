#include "output.h"
#include <chrono>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
void near(double actual, double expected, const char *message) {
    check(std::abs(actual - expected) < 1e-10, message);
}

/** Small, initially quiet scene; geometry away from walls isolates lifetime tests. */
template <int D> Config<D> scene() {
    Config<D> c;
    c.tank = {Vec<D>::Zero(), Vec<D>::Ones()};
    c.block = {Vec<D>::Constant(.4), Vec<D>::Constant(.45)};
    c.spacing = c.boundary_spacing = .025;
    c.support_radius = .1;
    c.gravity.setZero();
    c.adaptive = true;
    c.initial_dt = .001;
    c.max_dt = .004;
    c.duration = .2;
    c.frame_interval = .0001; // Every test step produces a replayable frame.
    c.particle_removal = {true, {Vec<D>::Constant(-.1), Vec<D>::Constant(1.1)}};
    return c;
}

/** Standalone particle fields with distinguishable entries in every array. */
template <int D> Particles<D> particles(std::size_t count) {
    Particles<D> p;
    p.id.resize(count);
    std::iota(p.id.begin(), p.id.end(), std::size_t{10});
    p.position.assign(count, Vec<D>::Zero());
    p.velocity.assign(count, Vec<D>::Zero());
    for (std::size_t i = 0; i < count; ++i) {
        p.density_ratio.push_back(1.0 + i);
        p.density_rate.push_back(2.0 + i);
        p.divergence.push_back(3.0 + i);
    }
    return p;
}

/** Independent outgoing totals also exercise negative gravitational potential. */
template <int D> void selection_and_accounting() {
    auto p = particles<D>(5);
    p.position[1][0] = p.position[1][1] = -2;
    p.position[3][0] = 2;
    p.position[3][1] = .75;
    p.position[4][0] = 1; // A point ON the cutoff remains active.
    p.velocity[1][0] = 2; p.velocity[1][1] = 3;
    p.velocity[3][0] = -1; p.velocity[3][1] = -2;
    if constexpr (D == 3) {
        p.position[3][2] = .25;
        p.velocity[1][2] = 4;
        p.velocity[3][2] = -3;
    }
    ParticleRemovalSettings<D> settings{true, {Vec<D>::Constant(-1), Vec<D>::Ones()}};
    Vec<D> gravity = Vec<D>::Zero(); gravity[1] = -9.81;
    const auto removed = find_particle_removal(p, settings, 2, gravity, Vec<D>::Zero().eval());
    check(removed.survivors == std::vector<std::size_t>({0, 2, 4}), "new-to-old selection");
    check(removed.events[0].id == 11 && removed.events[1].id == 13, "outgoing permanent IDs");
    near(removed.totals.mass, 4, "outgoing mass");
    near(removed.totals.kinetic_energy, D == 2 ? 18 : 43, "outgoing kinetic energy");
    near(removed.totals.potential_energy, -24.525, "signed outgoing potential");
    near(removed.totals.momentum[0], 2, "outgoing x momentum");
    near(removed.totals.momentum[1], 2, "outgoing y momentum");
    if constexpr (D == 2)
        near(removed.totals.angular_momentum, -10.5, "planar angular momentum");
    else {
        near(removed.totals.angular_momentum[0], -19.5, "spatial angular momentum x");
        near(removed.totals.angular_momentum[1], 27.5, "spatial angular momentum y");
        near(removed.totals.angular_momentum[2], -10.5, "spatial angular momentum z");
    }

    // Every field follows the same mapping, with no new identities assigned.
    retain_particles(p, removed.survivors);
    check(p.id == std::vector<std::size_t>({10, 12, 14}), "stable IDs after compaction");
    check(p.density_ratio == std::vector<double>({1, 3, 5}), "density mapping");
    check(p.density_rate == std::vector<double>({2, 4, 6}), "rate mapping");
    check(p.divergence == std::vector<double>({3, 5, 7}), "divergence mapping");
    settings.enabled = false;
    check(find_particle_removal(p, settings, 2, gravity, Vec<D>::Zero().eval()).events.empty(),
          "disabled cutoff does nothing");
    settings.enabled = true;
    p.position[0][0] = std::numeric_limits<double>::quiet_NaN();
    bool rejected = false;
    try { find_particle_removal(p, settings, 2, gravity, Vec<D>::Zero().eval()); }
    catch (const std::runtime_error &) { rejected = true; }
    check(rejected, "invalid state must not be silently deleted");
}

/** Two disconnected pairs seed different histories. Removing pair B must leave
 * pair A identical to an independently seeded, never-compacted reference solver.
 */
template <int D> void warm_history_mapping() {
    auto c = scene<D>();
    BoundarySamples<D> boundary;
    auto full = particles<D>(4);
    for (std::size_t i = 0; i < 4; ++i) full.position[i] = Vec<D>::Constant(.5);
    full.position[0][0] = .35; full.position[2][0] = .375;
    full.position[1][0] = .75; full.position[3][0] = .775;
    auto reference = full;
    const std::vector<std::size_t> survivors{0, 2};
    retain_particles(reference, survivors);
    SolverSettings settings{1e-5, 1e-5, .5, 1, 1, 1, true, .001};
    DfsphSolver<D> actual_solver(settings), reference_solver(settings);
    auto set_fields = [](Particles<D> &p) {
        p.density_ratio.assign(p.position.size(), 1.02);
        for (std::size_t i = 0; i < p.position.size(); ++i) {
            p.velocity[i].setZero();
            const double x = p.position[i][0];
            p.velocity[i][0] = x == .35 ? .15 : x == .375 ? -.15 : x == .75 ? .7 : -.7;
        }
    };
    auto seed = [&](DfsphSolver<D> &solver, Particles<D> p) {
        SphOperators<D> geometry(c, boundary);
        TankBoundaries<D> walls(c); walls.reset_contacts(p.position.size());
        geometry.rebuild(p, boundary);
        StepStats<D> stats;
        set_fields(p); solver.solve_density(p, geometry, walls, .001, c.mass(), stats);
        set_fields(p); solver.solve_divergence(p, geometry, walls, .001, c.mass(), stats);
    };
    seed(actual_solver, full);
    seed(reference_solver, reference);
    actual_solver.retain_particles(survivors);
    retain_particles(full, survivors);

    // Test both histories separately, retaining the same seeded initial state.
    for (bool density : {true, false}) {
        auto actual = actual_solver, expected = reference_solver;
        auto a = full, b = reference;
        SphOperators<D> geometry(c, boundary);
        TankBoundaries<D> walls(c); walls.reset_contacts(a.position.size());
        geometry.rebuild(a, boundary); set_fields(a); set_fields(b);
        StepStats<D> sa, sb;
        auto project = [&](DfsphSolver<D> &solver, Particles<D> &p, StepStats<D> &s) {
            return density ? solver.solve_density(p, geometry, walls, .001, c.mass(), s)
                           : solver.solve_divergence(p, geometry, walls, .001, c.mass(), s);
        };
        const auto pa = project(actual, a, sa), pb = project(expected, b, sb);
        check(std::abs(pb.after_warm_mean - pb.initial_mean) > 1e-8, "reference really uses warm start");
        near(pa.after_warm_mean, pb.after_warm_mean, "same warm residual after remapping");
        for (std::size_t i = 0; i < a.velocity.size(); ++i)
            check((a.velocity[i] - b.velocity[i]).norm() < 1e-12, "same warm-started velocity");
    }
}

/** At a wall plane, a remembered outside approach must survive compaction. */
void wall_history_mapping() {
    auto c = scene<2>(); auto p = particles<2>(2);
    p.position = {{.5, .5}, {-.01, .5}};
    TankBoundaries<2> walls(c); walls.reset_contacts(2);
    StepStats<2> stats;
    walls.constrain_velocity(p, .001, false, stats);
    p.position[1].x() = 0;
    retain_particles(p, {1}); walls.retain_particles({1});
    p.velocity[0] = {1, 0};
    walls.constrain_velocity(p, .001, false, stats);
    near(p.velocity[0].x(), 0, "outside approach side survives remapping");
}

/** End-to-end removal must release CFL, and preserve results when nothing exits. */
template <int D> void simulation_and_recording() {
    auto c = scene<D>();
    Simulation<D> sim(c);
    auto disabled = c; disabled.particle_removal.enabled = false;
    Simulation<D> control(disabled);
    for (int i = 0; i < 4; ++i) { sim.step(); control.step(); }
    check(sim.particles().velocity == control.particles().velocity &&
          sim.particles().position == control.particles().position, "no-exit state unchanged");

    // A detached fast particle initially limits dt, then disappears from CFL.
    sim.particles().position[0] = Vec<D>::Constant(-.2);
    sim.particles().velocity[0][1] = -50;
    sim.refresh_geometry(); sim.step();
    check(sim.removed().count == 1 && sim.particles().id.front() == 1, "one permanent ID removed");
    const double small_dt = sim.stats().dt;
    for (int i = 0; i < 40; ++i) sim.step();
    check(sim.stats().dt > 10 * small_dt, "CFL recovers with normal growth limit");
    const auto d = diagnostics(sim, 0);
    near(d.at("mass").template get<double>() + d.at("removed_mass").template get<double>(),
         c.mass() * c.particle_count(), "active plus outgoing mass");

    // Sparse-ID and empty-fluid recordings both need valid summaries and replay.
    const auto run = std::filesystem::temp_directory_path() /
        ("apple_removal_" + std::to_string(D) + "_" + std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count()));
    {
        Recorder<D> recorder(run, sim); recorder.record(sim);
        check(read_frame<D>(run / "frames/frame_000000.csv", sim.time()).id == sim.particles().id,
              "sparse IDs replay unchanged");
        for (auto &x : sim.particles().position) x = Vec<D>::Constant(-.3);
        for (auto &v : sim.particles().velocity) v.setZero();
        sim.refresh_geometry(); sim.step(); recorder.record(sim);
        check(sim.particles().position.empty(), "last fluid particle can leave");
        sim.step(); recorder.record(sim); // No divisions by zero in a subsequent step.
        const auto empty = diagnostics(sim, 0);
        check(empty.at("density_mean").is_null(), "no fabricated empty-fluid density");
        const auto summary = recorder.finish(sim);
        std::ostringstream text; print_run_summary(text, summary);
        check(summary.at("particle_count") == 0, "empty-fluid summary");
    }
    std::ifstream index(run / "frames.csv"); std::string line, last;
    while (std::getline(index, line)) last = line;
    const auto comma = last.find(',');
    check(read_frame<D>(run / last.substr(comma + 1), std::stod(last.substr(0, comma))).id.empty(),
          "header-only frame replays");
    std::filesystem::remove_all(run);
}

void config_validation() {
    auto c = scene<3>();
    check(Config<3>::parse(c.json()).particle_removal.enabled, "enabled cutoff round trip");
    auto j = c.json(); j.erase("particle_removal");
    check(!Config<3>::parse(j).particle_removal.enabled, "omitted cutoff disabled");
    for (int invalid = 0; invalid < 3; ++invalid) {
        auto bad = c.json();
        if (invalid == 0) bad["particle_removal"]["enabled"] = 1;
        if (invalid == 1) bad["particle_removal"]["min"] = {0, 0};
        if (invalid == 2) bad["particle_removal"]["max"] = {.5, .5, .5};
        bool rejected = false;
        try { Config<3>::parse(bad); } catch (const std::exception &) { rejected = true; }
        check(rejected, "invalid cutoff rejected");
    }
}
} // namespace

int main() {
    try {
        config_validation();
        selection_and_accounting<2>(); selection_and_accounting<3>();
        warm_history_mapping<2>(); warm_history_mapping<3>();
        wall_history_mapping();
        simulation_and_recording<2>(); simulation_and_recording<3>();
        std::cout << "Particle removal checks passed\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n'; return 1;
    }
}
