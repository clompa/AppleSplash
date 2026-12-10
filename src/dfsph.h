#pragma once
#include "sph_operators.h"

namespace apple {
/** Numerical controls only; tolerances are positive relative density changes.
 * Relaxation and the bounded warm guess are documented departures from Algorithms 2 and 3.
 */
struct SolverSettings {
    double density_tolerance, divergence_tolerance, relaxation;
    int min_density_iterations, min_divergence_iterations, max_iterations;
    bool warm_start;
};

/** Bender & Koschier 2015, Algorithms 2/3, in rest-volume-normalized form, D dimensions.
 * Geometry stays fixed during each solve. Wall contact is the retained tank
 * approximation and is called explicitly, separately from residual evaluation.
 * The algorithm itself contains no dimension; D only selects the particle and
 * geometry types. Only DfsphSolver<2> is compiled for now (the boundary samples
 * used by SphOperators are still 2D).
 */
template <int D> class DfsphSolver {
  public:
    explicit DfsphSolver(SolverSettings settings) : settings_(settings) {}
    /** Clear both pressure histories after reset or arbitrary external state changes. */
    void reset_history();
    /** Optional ledger is initialized by the caller from this solve's body poses.
     * Measurement/contact calls never write it; only applied pressure increments do.
     */
    ProjectionStats solve_density(Particles<D> &particles, const SphOperators<D> &geometry,
                                  TankBoundaries<D> &walls, double dt, double mass, StepStats<D> &step,
                                  PressureReactions<D> *reactions = nullptr);
    ProjectionStats solve_divergence(Particles<D> &particles, const SphOperators<D> &geometry,
                                     TankBoundaries<D> &walls, double dt, double mass,
                                     StepStats<D> &step, PressureReactions<D> *reactions = nullptr);

  private:
    SolverSettings settings_;
    // H_density = dt² * sum(kappa); H_divergence = dt * sum(kappa_v).
    // Timestep-scaled histories avoid carrying the wrong dt powers into adaptive steps.
    std::vector<double> density_history_, divergence_history_;
};
} // namespace apple
