#pragma once
#include "boundaries.h"
#include "kernel.h"
#include "neighbors.h"

namespace apple {
/** Position-dependent SPH data shared by both DFSPH solves.
 * Rebuild after advection; never rebuild inside a velocity solve.
 * g_ij = A grad_i W_ij [1/m], G_i includes fixed-wall gradients.
 */
class SphOperators {
  public:
    explicit SphOperators(const Config &config, const Boundaries &boundaries);
    void rebuild(Particles &particles, const Boundaries &boundaries);
    /** Eq. 6: compute (D rho/Dt)/rho0 [1/s], compression positive; divergence=-rate/s. */
    void update_rates(Particles &particles) const;
    /** Symmetric pressure update: v_i -= c_i G_i + sum_j c_j g_ij.
     * Coefficients [m²/s] must all be computed from the same velocity state (Jacobi).
     */
    void apply_pressure(Particles &particles, const std::vector<double> &coefficients) const;
    const std::vector<double> &inverse_diagonal() const {
        return inverse_diagonal_;
    }
    const auto &fluid_neighbors() const {
        return fluid_neighbors_;
    }
    const auto &boundary_neighbors() const {
        return boundary_neighbors_;
    }

  private:
    struct Gradient {
        std::size_t index;
        Vec2 value;
    };
    double area_, rest_density_;
    CubicSpline2D kernel_;
    NeighborGrid fluid_grid_, boundary_grid_;
    std::vector<std::vector<std::size_t>> fluid_neighbors_, boundary_neighbors_;
    std::vector<std::vector<Gradient>> fluid_gradients_;
    Positions gradient_sum_;
    std::vector<double> inverse_diagonal_;
};
} // namespace apple
