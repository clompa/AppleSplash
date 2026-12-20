#include "water_state.h"
#include "scene_initialization.h"
#include <fstream>
#include <stdexcept>

namespace apple {
namespace {
template <int D> Json array(const Vec<D> &v) {
    Json result = Json::array();
    for (int axis = 0; axis < D; ++axis)
        result.push_back(v[axis]);
    return result;
}

// Keep the compatibility contract explicit and independent of config.json().
// Duration, output cadence and new rigid bodies are allowed to change.
template <int D> Json settings(const Config<D> &c) {
    return {{"tank_min", array(c.tank.min)}, {"tank_max", array(c.tank.max)},
            {"block_min", array(c.block.min)}, {"block_max", array(c.block.max)},
            {"spacing", c.spacing}, {"rest_density", c.rest_density},
            {"slice_depth", c.slice_depth}, {"support_radius", c.support_radius},
            {"boundary_spacing", c.boundary_spacing},
            {"boundary_offset_ratio", c.boundary_offset_ratio},
            {"gravity", array(c.gravity)}, {"xsph_epsilon", c.xsph_epsilon}};
}

template <int D> Vec<D> vector(const Json &j) {
    if (!j.is_array() || j.size() != D)
        throw std::runtime_error("Water state needs dimension-matching vectors");
    Vec<D> v;
    for (int axis = 0; axis < D; ++axis) {
        if (!j[axis].is_number())
            throw std::runtime_error("Water state vector components must be numbers");
        v[axis] = j[axis].get<double>();
    }
    if (!v.allFinite())
        throw std::runtime_error("Non-finite water state");
    return v;
}
} // namespace

template <int D>
Particles<D> read_water_state(const std::filesystem::path &path, const Config<D> &config) {
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("Cannot open water state: " + path.string());
    Json saved;
    input >> saved;
    if (saved.at("schema_version") != 1 || saved.at("dimension") != D)
        throw std::runtime_error("Unsupported water state version/dimension");
    const Json expected = settings(config);
    for (const auto &item : expected.items())
        if (saved.at("settings").at(item.key()) != item.value())
            throw std::runtime_error("Water state mismatch: " + item.key());

    const auto &rows = saved.at("particles");
    if (!rows.is_array() || rows.size() != config.lattice_size())
        throw std::runtime_error("Water state must retain the complete initial water lattice count");
    Particles<D> particles;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto &row = rows[i];
        if (!row.at("id").is_number_integer() || row.at("id") != i)
            throw std::runtime_error("Water state IDs must be contiguous and ordered from zero");
        const Vec<D> x = vector<D>(row.at("position"));
        const Vec<D> v = vector<D>(row.at("velocity"));
        if (!config.tank.contains(x))
            throw std::runtime_error("Water state particle lies outside the tank");
        // Never silently delete or move water to fit a newly inserted solid.
        if (!initial_fluid_position_allowed(x, config))
            throw std::runtime_error("New object overlaps loaded water (including half-cell clearance)");
        particles.id.push_back(i);
        particles.position.push_back(x);
        particles.velocity.push_back(v);
    }
    return particles; // Derived density/rate fields are rebuilt by Simulation.
}

template <int D>
void write_water_state(const std::filesystem::path &path, const Config<D> &config,
                       const Particles<D> &particles, double source_time) {
    if (!config.objects.empty() || particles.position.size() != config.lattice_size() ||
        particles.id.size() != particles.position.size() ||
        particles.velocity.size() != particles.position.size())
        throw std::runtime_error("Save water state requires complete water-only particle state");
    if (!std::isfinite(source_time) || source_time < 0)
        throw std::runtime_error("Invalid water state source time");
    Json rows = Json::array();
    for (std::size_t i = 0; i < particles.position.size(); ++i) {
        if (particles.id[i] != i || !particles.position[i].allFinite() ||
            !particles.velocity[i].allFinite() || !config.tank.contains(particles.position[i]))
            throw std::runtime_error("Cannot save missing, non-finite or out-of-tank water");
        rows.push_back({{"id", i}, {"position", array(particles.position[i])},
                        {"velocity", array(particles.velocity[i])}});
    }
    if (std::filesystem::exists(path))
        throw std::runtime_error("Refusing to overwrite water state: " + path.string());
    std::ofstream output(path);
    output.exceptions(std::ios::failbit | std::ios::badbit);
    output << Json({{"schema_version", 1}, {"dimension", D},
                    {"kind", "physical_water_state_not_solver_checkpoint"},
                    {"source_time", source_time}, {"settings", settings(config)},
                    {"particles", rows}}).dump(2) << '\n';
}

template Particles<2> read_water_state(const std::filesystem::path &, const Config<2> &);
template Particles<3> read_water_state(const std::filesystem::path &, const Config<3> &);
template void write_water_state(const std::filesystem::path &, const Config<2> &, const Particles<2> &, double);
template void write_water_state(const std::filesystem::path &, const Config<3> &, const Particles<3> &, double);
} // namespace apple
