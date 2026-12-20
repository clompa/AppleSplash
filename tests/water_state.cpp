#include "output.h"
#include "water_state.h"
#include <chrono>
#include <fstream>
#include <iostream>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
template <class Operation> void rejects(Operation operation, const char *message) {
    bool failed = false;
    try { operation(); } catch (const std::exception &) { failed = true; }
    check(failed, message);
}

template <int D> Config<D> tank() {
    Config<D> c;
    c.tank.min = Vec<D>::Zero();
    c.tank.max = Vec<D>::Constant(0.2);
    c.tank.max[1] = 0.3;
    c.block.min = Vec<D>::Zero();
    c.block.max = Vec<D>::Constant(0.1);
    c.spacing = c.boundary_spacing = 0.025;
    c.support_radius = 2 * c.spacing;
    c.initial_dt = c.max_dt = 0.001;
    c.duration = 0.01;
    c.density_tolerance = 1e-4;
    c.divergence_tolerance = 1e-3;
    c.max_iterations = 1000;
    c.save_water_state = true;
    return c;
}

template <int D> void round_trip(const std::filesystem::path &directory) {
    auto c = tank<D>();
    Simulation<D> source(c);
    Recorder<D> recorder(directory, source);
    recorder.record(source);
    while (!source.finished()) {
        source.step();
        recorder.record(source);
    }
    check(recorder.finish(source).at("status") == "completed", "water preparation completed");
    const auto state = directory / "water_state.json";
    check(std::filesystem::is_regular_file(state), "state exported after completion");

    auto next = c;
    next.save_water_state = false;
    next.duration = 0.02; // New experiment duration, not the source clock.
    next.water_state = state;
    // Parsing resolves paths against the scene file and serialization preserves the input.
    auto definition = next.json();
    definition["scene"]["water_state"] = "water_state.json";
    next = Config<D>::parse(definition, directory);
    Simulation<D> loaded(next);
    check(loaded.time() == 0 && loaded.step_count() == 0, "new simulation starts at zero");
    check(loaded.removed().count == 0, "outflow ledger starts empty");
    check(loaded.particles().id == source.particles().id, "IDs preserved");
    check(loaded.particles().position == source.particles().position, "positions round-trip exactly");
    check(loaded.particles().velocity == source.particles().velocity, "velocities round-trip exactly");
    check(loaded.particles().density_ratio == source.particles().density_ratio, "derived density rebuilt");
    loaded.step();
    for (const auto &v : loaded.particles().velocity)
        check(v.allFinite(), "cold pressure history restarts finitely");
    check(loaded.stats().density.converged && loaded.stats().divergence.converged,
          "restarted projections converge");

    auto mismatch = next;
    mismatch.rest_density *= 2;
    rejects([&] { Simulation<D> wrong(mismatch); }, "reject material mismatch");
    mismatch = next;
    mismatch.tank.max[0] += 0.1;
    rejects([&] { Simulation<D> wrong(mismatch); }, "reject tank mismatch");
    rejects([&] { write_water_state<D>(state, c, source.particles(), source.time()); },
            "refuse state overwrite");

    // A recording freezes its own input and can be rerun after the original is moved.
    const auto replay = directory / "replay";
    Recorder<D> new_recorder(replay, loaded);
    check(std::filesystem::is_regular_file(replay / "initial_water_state.json"), "input frozen");
    const auto frozen = Config<D>::load(replay / "config.json");
    check(frozen.water_state == replay / "initial_water_state.json", "frozen path is portable");
    std::filesystem::rename(state, directory / "moved_original.json");
    Simulation<D> portable(frozen);
    check(portable.particles().position == source.particles().position, "rerun uses frozen water");

    // Corrupt ID order / missing particles must never silently change material labels.
    Json saved;
    std::ifstream(directory / "moved_original.json") >> saved;
    saved["particles"][0]["id"] = 5;
    const auto bad = directory / "bad.json";
    std::ofstream(bad) << saved.dump();
    rejects([&] { read_water_state<D>(bad, next); }, "reject corrupt IDs");
}

void new_sphere(const std::filesystem::path &directory) {
    auto c = tank<3>();
    c.save_water_state = false;
    c.water_state = directory / "moved_original.json";
    auto definition = c.json();
    definition["scene"]["objects"] = Json::array({{
        {"id", "sphere"}, {"shape", "mesh"}, {"motion", "dynamic"},
        {"asset", std::string(APPLE_SOURCE_DIR) + "/assets/runtime/sphere/metadata.json"},
        {"position", {0.1, 0.24, 0.1}}, {"density", 900}}});
    auto drop = Config<3>::parse(definition);
    Simulation<3> sim(drop);
    check(sim.rigid_bodies().size() == 2, "new sphere belongs to new scene");
    check(sim.rigid_bodies()[1].position == Vec3(0.1, 0.24, 0.1), "new sphere pose used");
    sim.step();
    check(sim.stats().density.converged, "loaded water plus sphere steps");
    definition["scene"]["objects"][0]["position"] = {0.05, 0.05, 0.05};
    rejects([&] { Simulation<3> overlap(Config<3>::parse(definition)); },
            "reject new solid intersecting loaded water");
}
} // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
        ("apple-water-state-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        std::filesystem::create_directory(directory);
        round_trip<2>(directory / "2d");
        round_trip<3>(directory / "3d");
        new_sphere(directory / "3d");
        std::filesystem::remove_all(directory);
        std::cout << "Water-state round trips, compatibility, reset and new-body checks passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        std::filesystem::remove_all(directory);
        return 1;
    }
}
