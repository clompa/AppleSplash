#include "config.h"
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace apple {
namespace {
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
Vec2 vector(const Json &j) {
    if (!j.is_array() || j.size() != 2)
        throw std::runtime_error("Expected a two-component vector");
    return {j.at(0).get<double>(), j.at(1).get<double>()};
}
Box box(const Json &j) {
    keys(j, {"min", "max"});
    return {vector(j.at("min")), vector(j.at("max"))};
}
Json array(const Vec2 &v) {
    return Json::array({v.x(), v.y()});
}
std::size_t count(double length, double spacing) {
    return static_cast<std::size_t>(std::floor(length / spacing + 1e-9));
}
} // namespace
Config Config::load(const std::filesystem::path &path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot open config: " + path.string());
    Json j;
    in >> j;
    return parse(j);
}
Config Config::parse(const Json &j) {
    keys(j, {"scene", "fluid", "sampling", "kernel", "solver", "time", "output"});
    Config c;
    if (j.contains("scene")) {
        const auto &s = j.at("scene");
        keys(s, {"tank", "fluid_block", "initial_velocity"});
        if (s.contains("tank"))
            c.tank = box(s.at("tank"));
        if (s.contains("fluid_block"))
            c.block = box(s.at("fluid_block"));
        if (s.contains("initial_velocity"))
            c.initial_velocity = vector(s.at("initial_velocity"));
    }
    if (j.contains("fluid")) {
        const auto &s = j.at("fluid");
        keys(s, {"rest_density", "slice_depth", "gravity"});
        c.rest_density = s.value("rest_density", c.rest_density);
        c.slice_depth = s.value("slice_depth", c.slice_depth);
        if (s.contains("gravity"))
            c.gravity = vector(s.at("gravity"));
    }
    if (j.contains("sampling")) {
        const auto &s = j.at("sampling");
        keys(s, {"particle_spacing", "expected_particle_count"});
        c.spacing = s.value("particle_spacing", c.spacing);
        if (s.contains("expected_particle_count")) {
            if (!s.at("expected_particle_count").is_number_integer())
                throw std::runtime_error("expected_particle_count must be an integer");
            const auto n = s.at("expected_particle_count").get<long long>();
            if (n <= 0)
                throw std::runtime_error("expected_particle_count must be positive");
            c.expected_count = static_cast<std::size_t>(n);
        }
    }
    c.support_radius = 4.0 * c.spacing;
    if (j.contains("kernel")) {
        const auto &s = j.at("kernel");
        keys(s, {"type", "support_radius"});
        if (s.value("type", "cubic_spline_2d") != "cubic_spline_2d")
            throw std::runtime_error("Only cubic_spline_2d is implemented");
        c.support_radius = s.value("support_radius", c.support_radius);
    }
    if (j.contains("solver")) {
        const auto &s = j.at("solver");
        keys(s, {"type", "density_tolerance", "divergence_tolerance", "relaxation",
                 "min_density_iterations", "min_divergence_iterations", "max_iterations",
                 "min_divergence_neighbors", "bulk_support_threshold"});
        if (s.value("type", "dfsph") != "dfsph")
            throw std::runtime_error("Only dfsph is implemented");
        c.density_tolerance = s.value("density_tolerance", c.density_tolerance);
        c.divergence_tolerance = s.value("divergence_tolerance", c.divergence_tolerance);
        c.relaxation = s.value("relaxation", c.relaxation);
        for (const auto *key : {"min_density_iterations", "min_divergence_iterations",
                                "max_iterations", "min_divergence_neighbors"})
            if (s.contains(key) && !s.at(key).is_number_integer())
                throw std::runtime_error(std::string(key) + " must be an integer");
        c.min_density_iterations = s.value("min_density_iterations", c.min_density_iterations);
        c.min_divergence_iterations =
            s.value("min_divergence_iterations", c.min_divergence_iterations);
        c.max_iterations = s.value("max_iterations", c.max_iterations);
        c.min_divergence_neighbors =
            s.value("min_divergence_neighbors", c.min_divergence_neighbors);
        c.bulk_support_threshold = s.value("bulk_support_threshold", c.bulk_support_threshold);
    }
    if (j.contains("time")) {
        const auto &s = j.at("time");
        keys(s, {"duration", "initial_dt", "min_dt", "max_dt", "cfl", "adaptive"});
        c.duration = s.value("duration", c.duration);
        c.initial_dt = s.value("initial_dt", c.initial_dt);
        c.min_dt = s.value("min_dt", c.min_dt);
        c.max_dt = s.value("max_dt", c.max_dt);
        c.cfl = s.value("cfl", c.cfl);
        c.adaptive = s.value("adaptive", c.adaptive);
    }
    if (j.contains("output")) {
        const auto &s = j.at("output");
        keys(s, {"frame_interval", "write_frames"});
        c.frame_interval = s.value("frame_interval", c.frame_interval);
        c.write_frames = s.value("write_frames", c.write_frames);
    }
    c.validate();
    return c;
}
std::size_t Config::nx() const {
    return count(block.max.x() - block.min.x(), spacing);
}
std::size_t Config::ny() const {
    return count(block.max.y() - block.min.y(), spacing);
}
void Config::validate() const {
    auto require = [](bool condition, const char *message) {
        if (!condition)
            throw std::runtime_error(message);
    };
    auto positive = [](double v) { return std::isfinite(v) && v > 0.0; };
    require(tank.min.allFinite() && tank.max.allFinite() && block.min.allFinite() &&
                block.max.allFinite(),
            "Non-finite box");
    require((tank.max.array() > tank.min.array()).all() &&
                (block.max.array() > block.min.array()).all(),
            "Boxes need positive dimensions");
    require(tank.contains(block.min) && tank.contains(block.max),
            "Initial fluid block must be inside tank");
    require(initial_velocity.allFinite() && gravity.allFinite(), "Non-finite velocity or gravity");
    require(positive(spacing) && positive(rest_density) && positive(slice_depth) &&
                positive(support_radius),
            "Invalid particle or kernel scale");
    require(support_radius >= 2.0 * spacing && support_radius <= 8.0 * spacing,
            "Support radius must be between 2 and 8 particle spacings");
    require((block.max - block.min).maxCoeff() / spacing < 100000 &&
                (tank.max - tank.min).maxCoeff() / spacing < 100000,
            "Scene too large for this reference implementation");
    require(nx() > 0 && ny() > 0 && nx() * ny() <= 1000000,
            "Fluid lattice is empty or exceeds one million particles");
    require(!expected_count || *expected_count == nx() * ny(),
            "expected_particle_count disagrees with generated lattice");
    require(positive(duration) && positive(initial_dt) && positive(min_dt) && positive(max_dt),
            "Invalid times");
    require(min_dt <= initial_dt && initial_dt <= max_dt, "Require min_dt <= initial_dt <= max_dt");
    require(positive(cfl) && cfl <= 0.5, "CFL must be in (0, 0.5]");
    require(positive(density_tolerance) && positive(divergence_tolerance),
            "Tolerances must be positive fractions");
    require(positive(relaxation) && relaxation <= 1.0, "Relaxation must be in (0, 1]");
    require(min_density_iterations >= 1 && min_divergence_iterations >= 1 &&
                max_iterations >= min_density_iterations &&
                max_iterations >= min_divergence_iterations,
            "Invalid iteration limits");
    require(min_divergence_neighbors >= 0 && positive(bulk_support_threshold) &&
                bulk_support_threshold <= 1.0,
            "Invalid support criteria");
    require(positive(frame_interval), "Frame interval must be positive");
}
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
        {"solver",
         {{"type", "dfsph"},
          {"density_tolerance", density_tolerance},
          {"divergence_tolerance", divergence_tolerance},
          {"relaxation", relaxation},
          {"min_density_iterations", min_density_iterations},
          {"min_divergence_iterations", min_divergence_iterations},
          {"max_iterations", max_iterations},
          {"min_divergence_neighbors", min_divergence_neighbors},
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
