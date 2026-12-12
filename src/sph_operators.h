#pragma once
#include "boundaries.h"
#include "kernel.h"
#include "neighbors.h"

namespace apple {
/** Position-dependent SPH data shared by both DFSPH solves, in D dimensions.
 * Rebuild after advection; never rebuild inside a velocity solve.
 * A = spacing^D is the rest volume per particle (an area in 2D, a volume in 3D).
 * g_ij = A grad_i W_ij [1/m], G_i includes boundary gradients.
 * Akinci V_b have the same units as A. Boundary positions, velocities and
 * V_b remain prescribed during each solve; continuity uses relative velocities.
 * Compiled for both 2D and 3D; the same operators handle both dimensions.
 */
template <int D> class SphOperators {
  public:
    explicit SphOperators(const Config<D> &config, const BoundarySamples<D> &boundaries);
    void rebuild(Particles<D> &particles, const BoundarySamples<D> &boundaries);
    /** Refresh prescribed velocities without rebuilding position-dependent data.
     * Fluid/boundary positions, sample identities and boundary weights must be
     * unchanged since rebuild(). Does not update particle rates; call update_rates()
     * before reading them (the density solver does this before its first residual).
     */
    void refresh_boundary_velocities(const BoundarySamples<D> &boundaries);
    /** Eq. 6: compute (D rho/Dt)/rho0 [1/s], compression positive; divergence=-rate/s. */
    void update_rates(Particles<D> &particles) const;
    /** Symmetric pressure update: v_i -= c_i G_i + sum_j c_j g_ij.
     * Coefficients [m²/s] must all be computed from the same velocity state (Jacobi).
     * This is -J^T c for the fluid-density Jacobian with prescribed boundaries.
     * It contains the boundary response already; no separate wall pressure is added.
     */
    void apply_pressure(Particles<D> &particles, const std::vector<double> &coefficients,
                        PressureReactions<D> *reactions = nullptr,
                        PressureApplication source = PressureApplication::Iteration) const;
    /** XSPH velocity smoothing (artificial viscosity), applied as a velocity filter:
     * v_i += epsilon * sum_j w_ij (v_j - v_i),  w_ij = A W_ij / ((s_i + s_j) / 2).
     * Symmetric weights (w_ij = w_ji) make pair changes equal and opposite, so total fluid
     * momentum is conserved. Kinetic energy cannot increase while epsilon * sum_j w_ij <= 1
     * for every i (bulk sum_j w_ij ~ 0.9 at R = 4 spacings, so typical epsilon <= 0.1 is far
     * inside; the [0, 1] config range relies on it only loosely). Fluid-fluid only: boundary
     * samples are excluded, so walls stay free-slip and body reaction ledgers stay exact.
     * Uses the neighbour lists and density ratios of the last rebuild(), which must match
     * the current positions. All changes come from the input velocities (order-independent).
     * epsilon == 0 returns immediately, leaving velocities bitwise unchanged.
     */
    void apply_xsph(Particles<D> &particles, double epsilon) const;
    const std::vector<double> &inverse_diagonal() const {
        return inverse_diagonal_;
    }
    /** R² * (|G_i|² + sum_j |g_ij|²), before the denominator floor.
     * This dimensionless constraint response measures effective interactions,
     * including Akinci boundaries. Zero means the constraint cannot respond.
     * The squared-neighbor term stays positive in symmetric fluid interiors,
     * where the vector sum G_i can cancel despite strong support.
     */
    const std::vector<double> &constraint_response() const {
        return constraint_response_;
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
        Vec<D> value;
    };
    // Rest volume per particle A = spacing^D [m^D], rest density, particle mass.
    double particle_volume_, rest_density_, mass_;
    CubicSpline<D> kernel_;
    NeighborGrid<D> fluid_grid_, boundary_grid_;
    std::vector<std::vector<std::size_t>> fluid_neighbors_, boundary_neighbors_;
    std::vector<std::vector<Gradient>> fluid_gradients_, boundary_gradients_;
    Positions<D> boundary_velocities_; // Snapshot matching the frozen gradient cache.
    Positions<D> boundary_positions_;
    std::vector<std::size_t> boundary_owners_;
    bool has_boundary_motion_ = false;
    Positions<D> gradient_sum_;
    std::vector<double> inverse_diagonal_;
    std::vector<double> constraint_response_; // Unfloored response for history validity only.
};
} // namespace apple
