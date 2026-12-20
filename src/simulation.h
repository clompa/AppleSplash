#pragma once
#include "config.h"
#include "dfsph.h"

namespace apple {
/**
 * @brief DFSPH fluid solver in D dimensions with static, prescribed or dynamic bodies.
 * A step predicts gravity, corrects density, advects, then optionally corrects divergence.
 * The explicit wall-velocity constraint is additional to the SPH pressure response.
 * Compiled for D = 2 and D = 3 (3D: tank and prepared rigid meshes).
 */
template <int D> class Simulation {
  public:
    /**
     * @brief Validate parameters, initialize water, and prepare SPH geometry.
     * scene.water_state loads physical positions/velocities instead of sampling.
     * Every construction starts a new clock, body state and pressure/contact history.
     */
    explicit Simulation(const Config<D> &config);

    /**
     * @brief Advance one timestep, updating particle state and step statistics.
     * Does nothing after duration is reached. Throws on an unusable timestep or state.
     */
    void step();

    /**
     * @brief Rebuild neighborhoods, density ratios, projection factors, and rates.
     * Call after external state changes; also clears both pressure histories.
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
     * @brief Correct positive density-change rates for all particles.
     * @param dt Positive timestep [s]; geometry remains fixed during iteration.
     */
    ProjectionStats project_divergence(double dt);

    /**
     * @brief Return total particle kinetic energy [J] (2D: for the configured slice depth).
     */
    double kinetic_energy() const;

    /**
     * @brief Return gravitational potential energy [J], referenced to tank.min.
     */
    double potential_energy() const;

    /**
     * @brief Read the scene and solver parameters.
     */
    const Config<D> &config() const {
        return config_;
    }

    /**
     * @brief Access state for controlled tests; call refresh_geometry() after arbitrary state
     * edits.
     */
    Particles<D> &particles() {
        return particles_;
    }

    /**
     * @brief Read particle state and derived fields.
     */
    const Particles<D> &particles() const {
        return particles_;
    }

    /**
     * @brief Read current world-space boundary samples.
     */
    const BoundarySamples<D> &boundaries() const {
        return boundaries_.samples();
    }

    /** Read tank and object poses at the current simulation time. */
    const std::vector<RigidBody<D>> &rigid_bodies() const {
        return boundaries_.bodies();
    }

    /**
     * @brief Read cached fluid neighborhoods, including each particle itself.
     */
    const std::vector<std::vector<std::size_t>> &fluid_neighbors() const {
        return operators_.fluid_neighbors();
    }

    /**
     * @brief Read cached boundary neighborhoods.
     */
    const std::vector<std::vector<std::size_t>> &boundary_neighbors() const {
        return operators_.boundary_neighbors();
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
     * Includes per-body pressure impulses for both stages. Dynamic bodies consume
     * these after the solves; static and prescribed bodies only record them.
     */
    const StepStats<D> &stats() const {
        return stats_;
    }

    /** Cumulative outgoing fluid quantities, measured at their removal endpoints. */
    const RemovalTotals<D> &removed() const { return removed_; }

    /**
     * @brief Report whether the configured end time has been reached within roundoff.
     */
    bool finished() const;

  private:
    Config<D> config_;
    Particles<D> particles_;
    SceneBoundaries<D> boundaries_;
    TankBoundaries<D> walls_;
    SphOperators<D> operators_;
    double time_ = 0.0, previous_dt_;
    std::size_t step_count_ = 0;
    StepStats<D> stats_;
    DfsphSolver<D> solver_;
    RemovalTotals<D> removed_;
    void prepare_geometry();
    void remove_escaped_particles();
    void predict_velocity(const Vec<D> &acceleration, double dt);
    void advect_positions(double dt);
};
} // namespace apple
