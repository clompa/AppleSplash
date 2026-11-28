#include "config.h"
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace apple {
namespace {

/**
 * @brief Reject unknown fields rather than silently accepting configuration typos.
 */
void keys(const Json &j, std::initializer_list<const char *> allowed) {
    if (!j.is_object())
        throw std::runtime_error("Configuration sections must be objects");
    for (const auto &item : j.items()) {
        bool found = false;
        for (auto key : allowed)
            if (item.key() == key)
                found = true;
        if (!found)
            throw std::runtime_error("Unknown configuration key: " + item.key());
    }
}

/**
 * @brief Parse exactly two JSON components into an Eigen vector.
 */
Vec2 vector(const Json &j) {
    if (!j.is_array() || j.size() != 2)
        throw std::runtime_error("Expected a two-component vector");
    return {j.at(0).get<double>(), j.at(1).get<double>()};
}

/**
 * @brief Parse required lower and upper bounds for one scene rectangle.
 */
Box box(const Json &j) {
    keys(j, {"min", "max"});
    return {vector(j.at("min")), vector(j.at("max"))};
}

/**
 * @brief Encode an Eigen vector as a two-element JSON array.
 */
Json array(const Vec2 &v) {
    return Json::array({v.x(), v.y()});
}

/**
 * @brief Count complete lattice cells, tolerating roundoff near an integer ratio.
 */
std::size_t count(double length, double spacing) {
    return static_cast<std::size_t>(std::floor(length / spacing + 1e-9));
}
} // namespace

/**
 * @brief Read a configuration file and delegate semantic validation to parse().
 */
Config Config::load(const std::filesystem::path &path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot open config: " + path.string());
    Json j;
    in >> j;
    return parse(j);
}

/**
 * @brief Resolve optional sections against defaults, then validate the complete scene.
 */
Config Config::parse(const Json &input) {
    keys(input, {"scene", "fluid", "sampling", "kernel", "boundaries", "solver", "time", "output"});
    Config config;

    // Scene bounds and initial particle motion.
    if (input.contains("scene")) {
        const auto &section = input.at("scene");
        keys(section, {"tank", "fluid_block", "initial_velocity"});
        if (section.contains("tank"))
            config.tank = box(section.at("tank"));
        if (section.contains("fluid_block"))
            config.block = box(section.at("fluid_block"));
        if (section.contains("initial_velocity"))
            config.initial_velocity = vector(section.at("initial_velocity"));
    }

    // Material scale and constant body acceleration.
    if (input.contains("fluid")) {
        const auto &section = input.at("fluid");
        keys(section, {"rest_density", "slice_depth", "gravity"});
        config.rest_density = section.value("rest_density", config.rest_density);
        config.slice_depth = section.value("slice_depth", config.slice_depth);
        if (section.contains("gravity"))
            config.gravity = vector(section.at("gravity"));
    }

    // Particle resolution and an optional count assertion.
    if (input.contains("sampling")) {
        const auto &section = input.at("sampling");
        keys(section, {"particle_spacing", "expected_particle_count"});
        config.spacing = section.value("particle_spacing", config.spacing);
        if (section.contains("expected_particle_count")) {
            if (!section.at("expected_particle_count").is_number_integer())
                throw std::runtime_error("expected_particle_count must be an integer");
            const auto n = section.at("expected_particle_count").get<long long>();
            if (n <= 0)
                throw std::runtime_error("expected_particle_count must be positive");
            config.expected_count = static_cast<std::size_t>(n);
        }
    }

    // Default support follows spacing unless explicitly overridden.
    config.support_radius = 4.0 * config.spacing;
    if (input.contains("kernel")) {
        const auto &section = input.at("kernel");
        keys(section, {"type", "support_radius"});
        if (section.value("type", "cubic_spline_2d") != "cubic_spline_2d")
            throw std::runtime_error("Only cubic_spline_2d is implemented");
        config.support_radius = section.value("support_radius", config.support_radius);
    }

    // One surface sampling method; no legacy/model selector is maintained.
    if (input.contains("boundaries")) {
        const auto &section = input.at("boundaries");
        if (section.contains("sample_spacing_ratio"))
            throw std::runtime_error("sample_spacing_ratio is retired: use boundaries.sample_spacing "
                                     "in metres (old ratio times particle_spacing)");
        keys(section, {"sample_spacing", "inward_offset_ratio"});
        config.boundary_spacing = section.value("sample_spacing", config.boundary_spacing);
        config.boundary_offset_ratio =
            section.value("inward_offset_ratio", config.boundary_offset_ratio);
    }

    // DFSPH convergence controls and support eligibility.
    if (input.contains("solver")) {
        const auto &section = input.at("solver");
        keys(section, {"type", "density_tolerance", "divergence_tolerance", "relaxation",
                       "min_density_iterations", "min_divergence_iterations", "max_iterations",
                       "min_divergence_neighbors", "bulk_support_threshold", "warm_start",
                       "divergence_correction"});
        if (section.value("type", "dfsph") != "dfsph")
            throw std::runtime_error("Only dfsph is implemented");
        config.density_tolerance = section.value("density_tolerance", config.density_tolerance);
        config.divergence_tolerance =
            section.value("divergence_tolerance", config.divergence_tolerance);
        config.relaxation = section.value("relaxation", config.relaxation);
        for (const auto *key : {"min_density_iterations", "min_divergence_iterations",
                                "max_iterations", "min_divergence_neighbors"})
            if (section.contains(key) && !section.at(key).is_number_integer())
                throw std::runtime_error(std::string(key) + " must be an integer");
        config.min_density_iterations =
            section.value("min_density_iterations", config.min_density_iterations);
        config.min_divergence_iterations =
            section.value("min_divergence_iterations", config.min_divergence_iterations);
        config.max_iterations = section.value("max_iterations", config.max_iterations);
        if (section.value("min_divergence_neighbors", 0) != 0)
            throw std::runtime_error("min_divergence_neighbors is retired: remove it; DFSPH now "
                                     "clamps the denominator without excluding particles");
        config.warm_start = section.value("warm_start", config.warm_start);
        if (section.contains("divergence_correction") && !section.at("divergence_correction").is_boolean())
            throw std::runtime_error("divergence_correction must be a boolean");
        config.divergence_correction = section.value("divergence_correction", config.divergence_correction);
        config.bulk_support_threshold =
            section.value("bulk_support_threshold", config.bulk_support_threshold);
    }

    // Fixed/adaptive timestep controls.
    if (input.contains("time")) {
        const auto &section = input.at("time");
        keys(section, {"duration", "initial_dt", "min_dt", "max_dt", "cfl", "adaptive"});
        config.duration = section.value("duration", config.duration);
        config.initial_dt = section.value("initial_dt", config.initial_dt);
        config.min_dt = section.value("min_dt", config.min_dt);
        config.max_dt = section.value("max_dt", config.max_dt);
        config.cfl = section.value("cfl", config.cfl);
        config.adaptive = section.value("adaptive", config.adaptive);
    }

    // Recording cadence; diagnostics themselves are written every step.
    if (input.contains("output")) {
        const auto &section = input.at("output");
        keys(section, {"frame_interval", "write_frames"});
        config.frame_interval = section.value("frame_interval", config.frame_interval);
        config.write_frames = section.value("write_frames", config.write_frames);
    }
    config.validate();
    return config;
}

/**
 * @brief Count initial fluid columns without extending beyond the configured block.
 */
std::size_t Config::nx() const {
    return count(block.max.x() - block.min.x(), spacing);
}

/**
 * @brief Count initial fluid rows without extending beyond the configured block.
 */
std::size_t Config::ny() const {
    return count(block.max.y() - block.min.y(), spacing);
}

/**
 * @brief Check geometry and numerical assumptions required by the reference solver.
 */
void Config::validate() const {
    auto require = [](bool condition, const char *message) {
        if (!condition)
            throw std::runtime_error(message);
    };
    auto positive = [](double v) { return std::isfinite(v) && v > 0.0; };

    // Geometry must be finite, nonempty, and contained in the tank initially.
    require(tank.min.allFinite() && tank.max.allFinite() && block.min.allFinite() &&
                block.max.allFinite(),
            "Non-finite box");
    require((tank.max.array() > tank.min.array()).all() &&
                (block.max.array() > block.min.array()).all(),
            "Boxes need positive dimensions");
    require(tank.contains(block.min) && tank.contains(block.max),
            "Initial fluid block must be inside tank");
    require(initial_velocity.allFinite() && gravity.allFinite(), "Non-finite velocity or gravity");

    // Sampling and kernel scales must produce a practical, nonempty lattice.
    require(positive(spacing) && positive(rest_density) && positive(slice_depth) &&
                positive(support_radius),
            "Invalid particle or kernel scale");
    require(support_radius >= 2.0 * spacing && support_radius <= 8.0 * spacing,
            "Support radius must be between 2 and 8 particle spacings");
    require(positive(boundary_spacing) &&
                boundary_spacing <= support_radius,
            "Boundary sample spacing must be positive and no larger than kernel support");
    require(positive(boundary_offset_ratio) && positive(boundary_offset()) &&
                boundary_offset() < support_radius,
            "Boundary inward offset must be positive and smaller than kernel support");
    const Vec2 tank_size = tank.max - tank.min;
    const double boundary_intervals =
        std::ceil((tank_size.x() + 2.0 * boundary_offset()) / boundary_spacing) +
        2.0 * std::ceil((tank_size.y() + boundary_offset()) / boundary_spacing);
    require(std::isfinite(boundary_intervals) && boundary_intervals + 1 <= 1000000,
            "Boundary sampling exceeds one million samples");
    require((block.max - block.min).maxCoeff() / spacing < 100000 &&
                (tank.max - tank.min).maxCoeff() / spacing < 100000,
            "Scene too large for this reference implementation");
    require(nx() > 0 && ny() > 0 && nx() * ny() <= 1000000,
            "Fluid lattice is empty or exceeds one million particles");
    require(!expected_count || *expected_count == nx() * ny(),
            "expected_particle_count disagrees with generated lattice");

    // Timestep bounds must be ordered; residual tolerances and relaxation must be positive.
    require(positive(duration) && positive(initial_dt) && positive(min_dt) && positive(max_dt),
            "Invalid times");
    require(min_dt <= initial_dt && initial_dt <= max_dt, "Require min_dt <= initial_dt <= max_dt");
    require(positive(cfl) && cfl <= 0.5, "CFL must be in (0, 0.5]");
    require(positive(density_tolerance) && positive(divergence_tolerance),
            "Tolerances must be positive fractions");
    require(positive(relaxation) && relaxation <= 1.0, "Relaxation must be in (0, 1]");

    // Iteration minima, support criteria, and output cadence must be usable.
    require(min_density_iterations >= 1 && min_divergence_iterations >= 1 &&
                max_iterations >= min_density_iterations &&
                max_iterations >= min_divergence_iterations,
            "Invalid iteration limits");
    require(positive(bulk_support_threshold) && bulk_support_threshold <= 1.0,
            "Invalid support criteria");
    require(positive(frame_interval), "Frame interval must be positive");
}

/**
 * @brief Build a rerunnable JSON description of the resolved configuration.
 */
Json Config::json() const {
    Json j = {
        {"scene",
         {{"tank", {{"min", array(tank.min)}, {"max", array(tank.max)}}},
          {"fluid_block", {{"min", array(block.min)}, {"max", array(block.max)}}},
          {"initial_velocity", array(initial_velocity)}}},
        {"fluid",
         {{"rest_density", rest_density},
          {"slice_depth", slice_depth},
          {"gravity", array(gravity)}}},
        {"sampling", {{"particle_spacing", spacing}, {"expected_particle_count", nx() * ny()}}},
        {"kernel", {{"type", "cubic_spline_2d"}, {"support_radius", support_radius}}},
        {"boundaries", {{"sample_spacing", boundary_spacing},
                        {"inward_offset_ratio", boundary_offset_ratio}}},
        {"solver",
         {{"type", "dfsph"},
          {"density_tolerance", density_tolerance},
          {"divergence_tolerance", divergence_tolerance},
          {"relaxation", relaxation},
          {"min_density_iterations", min_density_iterations},
          {"min_divergence_iterations", min_divergence_iterations},
          {"max_iterations", max_iterations},
          {"warm_start", warm_start},
          {"divergence_correction", divergence_correction},
          {"bulk_support_threshold", bulk_support_threshold}}},
        {"time",
         {{"duration", duration},
          {"initial_dt", initial_dt},
          {"min_dt", min_dt},
          {"max_dt", max_dt},
          {"cfl", cfl},
          {"adaptive", adaptive}}},
        {"output", {{"frame_interval", frame_interval}, {"write_frames", write_frames}}}};
    return j;
}
} // namespace apple
