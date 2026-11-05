#pragma once
#include <Eigen/Core>
#include <filesystem>
#include <nlohmann/json.hpp>
#include <optional>
#include <string>

namespace apple {
using Vec2 = Eigen::Vector2d;
using Json = nlohmann::json;
struct Box {
    Vec2 min{0.0, 0.0};
    Vec2 max{2.0, 1.0};
    bool contains(const Vec2 &p) const {
        return (p.array() >= min.array()).all() && (p.array() <= max.array()).all();
    }
};
struct Config {
    Box tank, block{{0.0, 0.0}, {0.5, 0.6}};
    Vec2 initial_velocity{0.0, 0.0}, gravity{0.0, -9.81};
    double spacing = 0.01, rest_density = 1000.0, slice_depth = 1.0;
    double support_radius = 0.04;
    std::optional<std::size_t> expected_count;
    double duration = 2.0, initial_dt = 0.001, min_dt = 1e-6, max_dt = 0.002, cfl = 0.4;
    bool adaptive = false;
    double density_tolerance = 1e-5, divergence_tolerance = 1e-5, relaxation = 0.5;
    int min_density_iterations = 2, min_divergence_iterations = 1, max_iterations = 100;
    int min_divergence_neighbors = 6;
    double bulk_support_threshold = 0.95, frame_interval = 0.02;
    bool write_frames = true;
    static Config load(const std::filesystem::path &path);
    static Config parse(const Json &j);
    void validate() const;
    Json json() const;
    std::size_t nx() const;
    std::size_t ny() const;
    double area() const {
        return spacing * spacing;
    }
    double mass() const {
        return rest_density * area() * slice_depth;
    }
};
} // namespace apple
