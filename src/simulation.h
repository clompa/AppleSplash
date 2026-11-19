#pragma once
#include "config.h"
#include "kernel.h"
#include "neighbors.h"
#include <array>

namespace apple {

/**
 * @brief Fluid samples and derived SPH fields, indexed by stable particle ID.
 * Density is stored as rho/rho0; density_rate is (D rho/Dt)/rho0 [1/s].
 */
struct Particles {
    Positions position, velocity;
    std::vector<double> density_ratio, density_rate, divergence;
    // Array index is a stable particle ID; particles are never sorted or deleted.
};

/**
 * @brief Stationary wall samples and their quadrature areas [m^2].
 */
struct Boundaries {
    Positions position;
    std::vector<double> area;
};

/**
 * @brief Convergence and kinetic-energy changes from one DFSPH correction.
 * kinetic_change includes contact; contact_kinetic_change is that included subset.
 */
struct ProjectionStats {
    int iterations = 0, eligible = 0;
    double initial_mean = 0.0, final_mean = 0.0, final_max = 0.0, kinetic_change = 0.0;
    double contact_kinetic_change = 0.0;
    bool converged = true;
};

/**
 * @brief Diagnostics for the most recently completed timestep, not cumulative totals.
 */
struct StepStats {
    double dt = 0.0, wall_seconds = 0.0;
    ProjectionStats density, divergence;
    std::size_t wall_contacts = 0;
    double contact_kinetic_change = 0.0, wall_crossing_depth = 0.0;
    Vec2 contact_impulse{0.0, 0.0};
};

/**
 * @brief Single-threaded 2D fluid solver with fixed tank boundaries.
 * A step predicts gravity, corrects density, advects, then corrects divergence.
 * The explicit wall-velocity constraint is additional to the SPH pressure response.
 */
class Simulation {
  public:
    /**
     * @brief Validate parameters, sample the initial scene, and prepare SPH geometry.
     */
    explicit Simulation(const Config &config);

    /**
     * @brief Advance one timestep, updating particle state and step statistics.
     * Does nothing after duration is reached. Throws on an unusable timestep or state.
     */
    void step();

    /**
     * @brief Rebuild neighborhoods, density ratios, projection factors, and rates.
     * Call after externally changing positions; the projections assume these caches are current.
     */
    void refresh_geometry();

    /**
     * @brief Recompute density-change rates and divergence from current velocities.
     * Uses cached gradients, so positions must not have changed since refresh_geometry().
     */
    void update_rates();

    /**
     * @brief Correct positive predicted density error by modifying velocities only.
     * @param dt Positive timestep [s]; positions and neighborhoods remain fixed.
     */
    ProjectionStats project_density(double dt);

    /**
     * @brief Correct positive density-change rates using eligible fluid neighborhoods.
     * @param dt Positive timestep [s]; sparsely supported particles are excluded as configured.
     */
    ProjectionStats project_divergence(double dt);

    /**
     * @brief Return total particle kinetic energy [J] for the configured slice depth.
     */
    double kinetic_energy() const;

    /**
     * @brief Return gravitational potential energy [J], referenced to tank.min.
     */
    double potential_energy() const;

    /**
     * @brief Read the scene and solver parameters.
     */
    const Config &config() const {
        return config_;
    }

    /**
     * @brief Access state for controlled tests; refresh geometry after editing positions.
     */
    Particles &particles() {
        return particles_;
    }

    /**
     * @brief Read particle state and derived fields.
     */
    const Particles &particles() const {
        return particles_;
    }

    /**
     * @brief Read stationary boundary samples.
     */
    const Boundaries &boundaries() const {
        return boundaries_;
    }

    /**
     * @brief Read cached fluid neighborhoods, including each particle itself.
     */
    const std::vector<std::vector<std::size_t>> &fluid_neighbors() const {
        return fluid_neighbors_;
    }

    /**
     * @brief Read cached boundary neighborhoods.
     */
    const std::vector<std::vector<std::size_t>> &boundary_neighbors() const {
        return boundary_neighbors_;
    }

    /**
     * @brief Return elapsed simulation time [s].
     */
    double time() const {
        return time_;
    }

    /**
     * @brief Return the number of completed timesteps.
     */
    std::size_t step_count() const {
        return step_count_;
    }

    /**
     * @brief Read the most recent step diagnostics.
     */
    const StepStats &stats() const {
        return stats_;
    }

    /**
     * @brief Report whether the configured end time has been reached within roundoff.
     */
    bool finished() const;

  private:
    /**
     * @brief One fluid neighbor index and its rest-area-weighted kernel gradient.
     */
    struct Gradient {
        std::size_t index;
        Vec2 value;
    };
    // Scene parameters and particle state.
    Config config_;
    CubicSpline2D kernel_;
    Particles particles_;
    Boundaries boundaries_;

    // Geometry caches, reused while the iterative projections change velocities.
    NeighborGrid fluid_grid_, boundary_grid_;
    std::vector<std::vector<std::size_t>> fluid_neighbors_, boundary_neighbors_;
    std::vector<std::vector<Gradient>> fluid_gradients_;
    Positions gradient_sum_;
    std::vector<std::array<int, 3>> wall_side_;
    std::vector<double> inverse_diagonal_;

    // Simulation clock and diagnostics.
    double time_ = 0.0, previous_dt_;
    std::size_t step_count_ = 0;
    StepStats stats_;

    /**
     * @brief Fill bottom and side wall volumes with a regular sampling; leave the top open.
     */
    void initialize_boundaries();

    /**
     * @brief Shared relaxed Jacobi solve for the density or density-rate constraint.
     * Residuals are compression-only. Geometry stays fixed; velocities and contact statistics
     * change.
     */
    ProjectionStats project(double dt, bool correct_density);

    /**
     * @brief Choose fixed or CFL-limited dt and shorten the last step to the remaining time.
     */
    double choose_dt() const;

    /**
     * @brief Enforce frictionless nonpenetration against finite tank-wall segments.
     * Before advection, restrict swept crossings; afterward, remove inward contact velocity.
     * Updates velocities and impulse/energy counters without correcting positions.
     */
    void constrain_wall_velocity(double dt, bool before_advection);
};
} // namespace apple
