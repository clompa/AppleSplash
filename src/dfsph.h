#pragma once
#include "sph_operators.h"

namespace apple {
/** Numerical controls only; tolerances are positive relative density changes.
 * Relaxation damps new Jacobi increments; it does not scale the reused warm guess.
 */
struct SolverSettings {
    double density_tolerance, divergence_tolerance, relaxation;
    int min_density_iterations, min_divergence_iterations, max_iterations;
    bool warm_start;
    double warm_start_min_response = 1e-3;
    // Weights of the reused pressure guess, per stage. 1 reuses the full previous
    // pressure (the paper's wording); SPlisHSPlasH uses 0.5. Both default to 1 so
    // existing configs reproduce their results bitwise.
    double density_warm_start_scale = 1.0, divergence_warm_start_scale = 1.0;
};

/** Bender & Koschier 2015, Algorithms 2/3, in rest-volume-normalized form, D dimensions.
 * Geometry stays fixed during each solve. Wall contact is the retained tank
 * approximation and is called explicitly, separately from residual evaluation.
 * The algorithm itself contains no dimension; D only selects the particle and
 * geometry types. Compiled for D = 2 and D = 3.
 */
template <int D> class DfsphSolver {
  public:
    explicit DfsphSolver(SolverSettings settings) : settings_(settings) {}
    /** Clear both pressure histories after reset or arbitrary external state changes. */
    void reset_history();
    /** Keep each survivor's own cached guesses when compacting fluid storage. */
    void retain_particles(const std::vector<std::size_t> &survivors);
    /** Clear both cached guesses where effective interactions have disappeared.
     * Call after every geometry rebuild, even without an intervening projection:
     * otherwise a temporarily isolated particle could later revive stale pressure.
     * Returns the number of nonzero history entries cleared (both stages counted).
     * This never changes velocities or pressure already applied inside a solve.
     */
    std::size_t invalidate_unsupported_history(const SphOperators<D> &geometry);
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
