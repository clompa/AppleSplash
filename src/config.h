#pragma once
#include "object_config.h"
#include "rigid_contact.h"
#include "particle_removal.h"
#include "types.h"
#include <filesystem>
#include <nlohmann/json.hpp>
#include <optional>
#include <string>
#include <vector>

namespace apple {
using Json = nlohmann::json;

/**
 * @brief SI-unit scene, sampling, solver, time, and output parameters for dimension D.
 * JSON may override defaults; validate() checks cross-field consistency. Particle rest
 * volume (spacing^D) and mass are derived from spacing; in 2D the mass also includes
 * the configured out-of-plane slice depth.
 * The JSON key "dimension" (default 2) must equal D.
 * Dimension-specific parts are helper functions in config.cpp (object parsing/checks/
 * JSON, the tank boundary sample budget). In 3D: prepared triangle meshes, no slice_depth (it is
 * rejected and not written), default support radius 2 * spacing (4 * spacing in 2D),
 * default inward offset 0.6 * spacing (flat-wall value; 1.3 in 2D), default Jacobi
 * relaxation 0.5 (0.25 in 2D).
 */
/** The "dimension" recorded in a JSON config file: 2 if the key is missing (every config
 * written before 3D existed), else its integer value. Throws if it is not 2 or 3.
 * Lets programs choose Config<2> or Config<3> before parsing the rest.
 */
int config_dimension(const std::filesystem::path &path);

template <int D> struct Config {

    // Scene geometry and material properties.
    Box<D> tank = default_tank(), block = default_block();
    Vec<D> initial_velocity = Vec<D>::Zero(), gravity = default_gravity();
    std::vector<ObjectConfig<D>> objects; // One optional object: 2D analytic shape or 3D prepared mesh.
    RigidContactSettings rigid_contact; // Object-tank only; no fluid-object fallback.
    ParticleRemovalSettings<D> particle_removal; // Optional open-domain fluid cutoff.

    // Sampling resolution and kernel support; support is distinct from particle spacing.
    double spacing = 0.01, rest_density = 1000.0, slice_depth = 1.0;
    double support_radius = 0.04;
    std::optional<std::size_t> expected_count;

    // XSPH velocity smoothing (artificial viscosity), dimensionless fraction in [0, 1]
    // applied once per step. 0 disables it and reproduces results without XSPH exactly.
    double xsph_epsilon = 0.0;

    // Independent target surface spacing [m]; offset remains relative to fluid spacing.
    // 2D: starting offset for the tested R=4*spacing layout, not a universal calibration.
    // 3D: 0.6 makes the first fluid layer at a FLAT wall exactly rest density for
    // R=2*spacing and samples every spacing (1.3 would put the samples out of reach).
    // The ideal lattice starts 0.4% over-dense in corners, but a settled tank reaches
    // rest density at faces, edges and corners alike (within 0.01%). 0.55 and 0.5 blow
    // up a resting tank, 0.65 and 0.7 lose 3-5% energy; samples every half spacing
    // change nothing (step 2c).
    double boundary_spacing = 0.01, boundary_offset_ratio = default_offset_ratio();
    double boundary_offset() const {
        return boundary_offset_ratio * spacing;
    }

    // Timestep policy and simulated duration [s].
    double duration = 2.0, initial_dt = 0.001, min_dt = 1e-6, max_dt = 0.002, cfl = 0.4;
    bool adaptive = false;

    // Compression-only residual tolerances (fractions, not percentages).
    // Jacobi relaxation: the stable range shrinks with the neighbour count. 2D, R=4*spacing:
    // 0.25 (0.5 diverges in the first step). 3D, R=2*spacing: 0.5 (0.75 diverges, 0.25
    // needs about twice the iterations and stops at the iteration cap in deep water,
    // which blew up a 6144-particle dam break) (step 2c).
    double density_tolerance = 1e-5, divergence_tolerance = 1e-5,
           relaxation = default_relaxation();
    int min_density_iterations = 2, min_divergence_iterations = 1, max_iterations = 200;
    bool warm_start = true;
    // Retain cached stiffness only while R² * constraint_diagonal exceeds this
    // dimensionless response. This guards history, not pressure participation.
    // Zero disables the weak-response cutoff but still clears exactly zero support.
    double warm_start_min_response = 1e-3;
    // Per-stage weight of the reused pressure guess, in [0, 1]. A full divergence
    // guess overshoots during impacts: compressing particles push their neighbors
    // apart, leaving interior expansion the pressure-only solve cannot undo.
    // 0.5 avoids it in the dam breaks; the density guess is kept at full weight
    // (removing all warm starts costs ~4x density iterations).
    double density_warm_start_scale = 1.0, divergence_warm_start_scale = 1.0;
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
    static Config parse(const Json &j, const std::filesystem::path &base_directory = {});

    /**
     * @brief Reject invalid geometry, numerical scales, counts, and iteration/time limits.
     */
    void validate() const;

    /**
     * @brief Serialize resolved parameters, including "dimension" and the derived
     * particle-count assertion.
     */
    Json json() const;

    /**
     * @brief Number of complete initial fluid cells along one axis (0 = x, 1 = y, 2 = z).
     */
    std::size_t cell_count(int axis) const;

    /**
     * @brief Candidate lattice cells before object exclusion: product of all cell counts.
     */
    std::size_t lattice_size() const;

    /** Actual initial fluid count after object exclusion, not the candidate lattice_size(). */
    std::size_t particle_count() const;

    /**
     * @brief Rest volume per fluid particle, spacing^D [m^D]: an area in 2D, a volume in 3D.
     */
    double particle_volume() const {
        if constexpr (D == 2)
            return spacing * spacing;
        else
            return spacing * spacing * spacing;
    }

    /**
     * @brief Particle mass [kg]: rho0 * spacing² * slice_depth in 2D, rho0 * spacing³ in 3D.
     */
    double mass() const {
        if constexpr (D == 2)
            return rest_density * particle_volume() * slice_depth;
        else
            return rest_density * particle_volume();
    }

  private:
    /** 2D defaults are the historical ones. 3D has no default scene: a zero box
     * fails validation, so tank and fluid block must be given explicitly. */
    static Box<D> default_tank() {
        if constexpr (D == 2)
            return {{0.0, 0.0}, {2.0, 1.0}};
        else
            return {};
    }
    static Box<D> default_block() {
        if constexpr (D == 2)
            return {{0.0, 0.0}, {0.5, 0.6}};
        else
            return {};
    }
    static double default_offset_ratio() {
        return D == 2 ? 1.3 : 0.6;
    }
    static double default_relaxation() {
        return D == 2 ? 0.25 : 0.5;
    }
    /** Gravity along -y ("y up") in both dimensions. Set the component explicitly:
     * -9.81 * Vec<D>::Unit(1) would turn the zero x component into -0.0. */
    static Vec<D> default_gravity() {
        Vec<D> g = Vec<D>::Zero();
        g[1] = -9.81;
        return g;
    }
};
} // namespace apple
