#pragma once
#include "kernel.h"
#include "neighbors.h"
#include <array>

namespace apple {
struct Particles {
    Positions position, velocity;
    std::vector<double> density_ratio, density_rate, divergence;
    // Array index is a stable particle ID; particles are never sorted or deleted.
};
struct Boundaries {
    Positions position;
    std::vector<double> area;
};
struct ProjectionStats {
    int iterations = 0, eligible = 0;
    double initial_mean = 0.0, final_mean = 0.0, final_max = 0.0, kinetic_change = 0.0;
    double contact_kinetic_change = 0.0;
    bool converged = true;
};
struct StepStats {
    double dt = 0.0, wall_seconds = 0.0;
    ProjectionStats density, divergence;
    std::size_t wall_contacts = 0;
    double contact_kinetic_change = 0.0, wall_crossing_depth = 0.0;
    Vec2 contact_impulse{0.0, 0.0};
};
class Simulation {
  public:
    explicit Simulation(const Config &config);
    void step();
    // Exposed for controlled experiments: after editing particle state, refresh geometry.
    void refresh_geometry();
    void update_rates();
    ProjectionStats project_density(double dt);
    ProjectionStats project_divergence(double dt);
    double kinetic_energy() const;
    double potential_energy() const;
    const Config &config() const {
        return config_;
    }
    Particles &particles() {
        return particles_;
    }
    const Particles &particles() const {
        return particles_;
    }
    const Boundaries &boundaries() const {
        return boundaries_;
    }
    const std::vector<std::vector<std::size_t>> &fluid_neighbors() const {
        return fluid_neighbors_;
    }
    const std::vector<std::vector<std::size_t>> &boundary_neighbors() const {
        return boundary_neighbors_;
    }
    double time() const {
        return time_;
    }
    std::size_t step_count() const {
        return step_count_;
    }
    const StepStats &stats() const {
        return stats_;
    }
    bool finished() const;

  private:
    struct Gradient {
        std::size_t index;
        Vec2 value;
    };
    Config config_;
    CubicSpline2D kernel_;
    Particles particles_;
    Boundaries boundaries_;
    NeighborGrid fluid_grid_, boundary_grid_;
    std::vector<std::vector<std::size_t>> fluid_neighbors_, boundary_neighbors_;
    std::vector<std::vector<Gradient>> fluid_gradients_;
    Positions gradient_sum_;
    std::vector<std::array<int, 3>> wall_side_;
    std::vector<double> inverse_diagonal_;
    double time_ = 0.0, previous_dt_;
    std::size_t step_count_ = 0;
    StepStats stats_;
    void initialize_boundaries();
    ProjectionStats project(double dt, bool density);
    double choose_dt() const;
    void constrain_wall_velocity(double dt, bool before_advection);
};
} // namespace apple
