#pragma once
#include "boundaries.h"
#include "kernel.h"
#include "neighbors.h"

namespace apple {
/** Position-dependent SPH data shared by both DFSPH solves.
 * Rebuild after advection; never rebuild inside a velocity solve.
 * g_ij = A grad_i W_ij [1/m], G_i includes fixed-wall gradients.
 * Static Akinci V_b are areas in this 2D formulation. Boundary positions and V_b
 * remain fixed during each solve; boundary velocities are assumed zero here.
 * Prescribed or dynamic motion requires extending continuity before using it.
 */
class SphOperators {
  public:
    explicit SphOperators(const Config &config, const BoundarySamples &boundaries);
    void rebuild(Particles &particles, const BoundarySamples &boundaries);
    /** Eq. 6: compute (D rho/Dt)/rho0 [1/s], compression positive; divergence=-rate/s. */
    void update_rates(Particles &particles) const;
    /** Symmetric pressure update: v_i -= c_i G_i + sum_j c_j g_ij.
     * Coefficients [m²/s] must all be computed from the same velocity state (Jacobi).
     * This is -J^T c for the normalized fluid-density Jacobian with fixed walls.
     * It contains the boundary response already; no separate wall pressure is added.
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
