#pragma once
#include "object_config.h"
#include "rigid_contact.h"
#include "types.h"
#include <filesystem>
#include <nlohmann/json.hpp>
#include <optional>
#include <string>
#include <vector>

namespace apple {
using Json = nlohmann::json;

/**
 * @brief SI-unit scene, sampling, solver, time, and output parameters.
 * JSON may override defaults; validate() checks cross-field consistency. Particle area
 * and mass are derived from spacing and the configured out-of-plane slice depth.
 */
struct Config {

    // Scene geometry and material properties.
    Box2 tank{{0.0, 0.0}, {2.0, 1.0}}, block{{0.0, 0.0}, {0.5, 0.6}};
    Vec2 initial_velocity{0.0, 0.0}, gravity{0.0, -9.81};
    std::vector<ObjectConfig> objects; // One optional circle or rectangle, for now.
    RigidContactSettings rigid_contact; // Object-tank only; no fluid-object fallback.

    // Sampling resolution and kernel support; support is distinct from particle spacing.
    double spacing = 0.01, rest_density = 1000.0, slice_depth = 1.0;
    double support_radius = 0.04;
    std::optional<std::size_t> expected_count;

    // XSPH velocity smoothing (artificial viscosity), dimensionless fraction in [0, 1]
    // applied once per step. 0 disables it and reproduces results without XSPH exactly.
    double xsph_epsilon = 0.0;

    // Independent target surface spacing [m]; offset remains relative to fluid spacing.
    // Starting offset for the tested R=4*spacing layout, not a universal calibration.
    double boundary_spacing = 0.01, boundary_offset_ratio = 1.3;
    double boundary_offset() const {
        return boundary_offset_ratio * spacing;
    }

    // Timestep policy and simulated duration [s].
    double duration = 2.0, initial_dt = 0.001, min_dt = 1e-6, max_dt = 0.002, cfl = 0.4;
    bool adaptive = false;

    // Compression-only residual tolerances (fractions, not percentages).
    double density_tolerance = 1e-5, divergence_tolerance = 1e-5, relaxation = 0.25;
    int min_density_iterations = 2, min_divergence_iterations = 1, max_iterations = 200;
    bool warm_start = true;
    // Ablation switch for step(): density correction and geometric contact stay enabled.
    bool divergence_correction = true;

    // Diagnostic support classification and saved-frame cadence.
    double bulk_support_threshold = 0.95, frame_interval = 0.02;
    bool write_frames = true;

    /**
     * @brief Read a JSON file and return validated parameters; throws on invalid input.
     */
    static Config load(const std::filesystem::path &path);

    /**
     * @brief Apply known JSON sections to defaults, reject unknown keys, and validate.
     */
    static Config parse(const Json &j);

    /**
     * @brief Reject invalid geometry, numerical scales, counts, and iteration/time limits.
     */
    void validate() const;

    /**
     * @brief Serialize resolved parameters, including the derived particle-count assertion.
     */
    Json json() const;

    /**
     * @brief Return the number of complete initial fluid cells along x.
     */
    std::size_t nx() const;

    /**
     * @brief Return the number of complete initial fluid cells along y.
     */
    std::size_t ny() const;

    /** Actual initial fluid count after object exclusion, not the candidate nx()*ny(). */
    std::size_t particle_count() const;

    /**
     * @brief Return represented rest area per fluid particle [m^2].
     */
    double area() const {
        return spacing * spacing;
    }

    /**
     * @brief Return particle mass [kg] for the configured rest density and slice depth.
     */
    double mass() const {
        return rest_density * area() * slice_depth;
    }
};
} // namespace apple
