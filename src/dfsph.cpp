#include "dfsph.h"
#include "parallel.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace apple {
namespace {
void require_timestep(double dt) {
    if (!std::isfinite(dt) || dt <= 0.0)
        throw std::invalid_argument("DFSPH requires a finite positive timestep");
}

// Measurement only: these functions never constrain or modify velocities.
void summarize(const std::vector<double> &residual, ProjectionStats &stats) {
    stats.eligible = static_cast<int>(residual.size());
    double sum = 0.0;
    stats.final_max = 0.0;
    for (double value : residual) {
        if (!std::isfinite(value))
            throw std::runtime_error("Non-finite DFSPH residual");
        sum += std::max(value, 0.0);
        stats.final_max = std::max(stats.final_max, value);
    }
    stats.final_mean = residual.empty() ? 0.0 : sum / residual.size();
}
template <int D>
void density_residual(const Particles<D> &p, double dt, std::vector<double> &residual,
                      ProjectionStats &stats) {
    for (std::size_t i = 0; i < residual.size(); ++i)
        residual[i] = p.density_ratio[i] + dt * p.density_rate[i] - 1.0;
    summarize(residual, stats);
}
template <int D>
void divergence_residual(const Particles<D> &p, double dt, std::vector<double> &residual,
                         ProjectionStats &stats) {
    for (std::size_t i = 0; i < residual.size(); ++i)
        residual[i] = dt * p.density_rate[i];
    summarize(residual, stats);
}

/** Convert an accumulated stiffness guess to c = dt*rho0*kappa/rho_i [m²/s].
 * scale=dt for H_density=dt²*kappa, scale=1 for H_div=dt*kappa_v.
 * s_i=rho_i/rho0 is positive because the density sum includes the particle itself.
 */
template <int D>
void warm_coefficients(const Particles<D> &p, const SphOperators<D> &geometry,
                       const std::vector<double> &residual, const std::vector<double> &history,
                       double dt, double scale, double relaxation, bool enabled,
                       std::vector<double> &coefficients) {
    for_each_particle(coefficients.size(), [&](std::size_t i) {
        const double guess = enabled && history.size() == coefficients.size()
                                 ? history[i] / (scale * p.density_ratio[i])
                                 : 0.0;
        // A transported stiffness can be enormous when a formerly weak gradient
        // gains support. Bound the guess by one current relaxed local update.
        // This limits only the initial guess; every particle remains in the solve.
        const double local_update =
            relaxation * std::max(residual[i], 0.0) * geometry.inverse_diagonal()[i] / dt;
        coefficients[i] = std::min(guess, local_update);
    });
}
template <int D>
void store_history(const Particles<D> &p, const std::vector<double> &accumulated, double scale,
                   std::vector<double> &history) {
    history.resize(accumulated.size());
    for_each_particle(history.size(), [&](std::size_t i) {
        history[i] = scale * p.density_ratio[i] * accumulated[i];
    });
}

// Eq. 8 and Algorithms 2/3 in rest-volume-normalized form: alpha=rho_i/(rho0² D_i)
// and c_i=dt*rho0*delta_kappa_i/rho_i. Density kappa has dt^-2, whereas
// divergence kappa_v has dt^-1. With r_density=s+dt*d-1 and r_div=dt*d,
// both stages therefore use delta_c=relaxation*r/(dt*D). Boundary terms are
// already in D and the velocity operator; no independent wall pressure is added.
template <int D>
void pressure_coefficients(const SphOperators<D> &geometry, const std::vector<double> &residual,
                           double dt, double relaxation, std::vector<double> &coefficients,
                           std::vector<double> &accumulated) {
    for_each_particle(coefficients.size(), [&](std::size_t i) {
        const double increment = relaxation * residual[i] * geometry.inverse_diagonal()[i] / dt;
        const double next = std::max(accumulated[i] + increment, 0.0);
        // Clamp accumulated pressure, not its increment: stale warm pressure must
        // be releasable without ever applying a net tensile pressure.
        coefficients[i] = next - accumulated[i];
        accumulated[i] = next;
        if (!std::isfinite(coefficients[i]))
            throw std::runtime_error("Non-finite DFSPH pressure coefficient");
    });
}
// Compression alone cannot detect excessive warm pressure: it may leave an
// expanding neighborhood. Active pressure must also have a small signed residual
// before it is accepted; otherwise keep iterating to release the stale guess.
double pressure_residual(const std::vector<double> &residual,
                         const std::vector<double> &accumulated) {
    double sum = 0.0;
    for (std::size_t i = 0; i < residual.size(); ++i)
        sum += accumulated[i] > 0.0 ? std::abs(residual[i]) : std::max(residual[i], 0.0);
    return residual.empty() ? 0.0 : sum / residual.size();
}

template <int D>
void finish_stats(ProjectionStats &stats, const Particles<D> &p, double mass, double initial_energy,
                  double initial_contact, const StepStats &step, double tolerance) {
    stats.converged = stats.final_pressure_mean <= tolerance;
    stats.kinetic_change = kinetic_energy(p, mass) - initial_energy;
    stats.contact_kinetic_change = step.contact_kinetic_change - initial_contact;
}
} // namespace

template <int D> void DfsphSolver<D>::reset_history() {
    density_history_.clear();
    divergence_history_.clear();
}

template <int D>
ProjectionStats DfsphSolver<D>::solve_density(Particles<D> &p, const SphOperators<D> &geometry,
                                              TankBoundaries<D> &walls, double dt, double mass,
                                              StepStats &step, PressureReactions *reactions) {
    require_timestep(dt);
    ProjectionStats stats;
    const double initial_energy = kinetic_energy(p, mass);
    const double initial_contact = step.contact_kinetic_change;
    std::vector<double> residual(p.velocity.size()), coefficients(p.velocity.size());

    // Retained wall approximation: contact precedes every residual measurement.
    walls.constrain_velocity(p, dt, true, step);
    geometry.update_rates(p);
    density_residual(p, dt, residual, stats);
    stats.initial_mean = stats.final_mean;

    warm_coefficients(p, geometry, residual, density_history_, dt, dt, settings_.relaxation,
                      settings_.warm_start, coefficients);
    auto accumulated = coefficients;
    // Record only the bounded guess actually applied, not the stored history.
    geometry.apply_pressure(p, coefficients, reactions, PressureApplication::WarmStart);
    walls.constrain_velocity(p, dt, true, step);
    geometry.update_rates(p);
    density_residual(p, dt, residual, stats);
    stats.after_warm_mean = stats.final_mean;
    stats.final_pressure_mean = pressure_residual(residual, accumulated);

    // Algorithm 3: predict rho*, compute every kappa, then adapt velocities.
    while (stats.iterations < settings_.max_iterations &&
           (stats.iterations < settings_.min_density_iterations ||
            stats.final_pressure_mean > settings_.density_tolerance)) {
        pressure_coefficients(geometry, residual, dt, settings_.relaxation, coefficients,
                              accumulated);
        // Includes negative release increments of accumulated pressure.
        geometry.apply_pressure(p, coefficients, reactions, PressureApplication::Iteration);
        walls.constrain_velocity(p, dt, true, step);
        geometry.update_rates(p);
        density_residual(p, dt, residual, stats);
        stats.final_pressure_mean = pressure_residual(residual, accumulated);
        ++stats.iterations;
    }
    store_history(p, accumulated, dt, density_history_);
    finish_stats(stats, p, mass, initial_energy, initial_contact, step,
                 settings_.density_tolerance);
    return stats;
}

template <int D>
ProjectionStats DfsphSolver<D>::solve_divergence(Particles<D> &p, const SphOperators<D> &geometry,
                                                 TankBoundaries<D> &walls, double dt, double mass,
                                                 StepStats &step, PressureReactions *reactions) {
    require_timestep(dt);
    ProjectionStats stats;
    const double initial_energy = kinetic_energy(p, mass);
    const double initial_contact = step.contact_kinetic_change;
    std::vector<double> residual(p.velocity.size()), coefficients(p.velocity.size());

    walls.constrain_velocity(p, dt, false, step);
    geometry.update_rates(p);
    divergence_residual(p, dt, residual, stats);
    stats.initial_mean = stats.final_mean;

    warm_coefficients(p, geometry, residual, divergence_history_, dt, 1.0, settings_.relaxation,
                      settings_.warm_start, coefficients);
    auto accumulated = coefficients;
    // This stage has its own ledger, including its actually applied warm guess.
    geometry.apply_pressure(p, coefficients, reactions, PressureApplication::WarmStart);
    walls.constrain_velocity(p, dt, false, step);
    geometry.update_rates(p);
    divergence_residual(p, dt, residual, stats);
    stats.after_warm_mean = stats.final_mean;
    stats.final_pressure_mean = pressure_residual(residual, accumulated);

    // Algorithm 2: evaluate D rho/Dt, compute every kappa_v, then adapt velocities.
    while (stats.iterations < settings_.max_iterations &&
           (stats.iterations < settings_.min_divergence_iterations ||
            stats.final_pressure_mean > settings_.divergence_tolerance)) {
        pressure_coefficients(geometry, residual, dt, settings_.relaxation, coefficients,
                              accumulated);
        geometry.apply_pressure(p, coefficients, reactions, PressureApplication::Iteration);
        walls.constrain_velocity(p, dt, false, step);
        geometry.update_rates(p);
        divergence_residual(p, dt, residual, stats);
        stats.final_pressure_mean = pressure_residual(residual, accumulated);
        ++stats.iterations;
    }
    store_history(p, accumulated, 1.0, divergence_history_);
    finish_stats(stats, p, mass, initial_energy, initial_contact, step,
                 settings_.divergence_tolerance);
    return stats;
}

// Explicit instantiation. Only D = 2 for now: StepStats and PressureReactions are
// still 2D types (TankBoundaries<3> needs them too), so DfsphSolver<3> would not compile yet.
// The helper templates above are compiled automatically where DfsphSolver<2> calls them.
template class DfsphSolver<2>;
} // namespace apple
