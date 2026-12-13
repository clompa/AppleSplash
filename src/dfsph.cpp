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
 * weight in [0, 1] reuses that fraction of the previous pressure.
 * s_i=rho_i/rho0 is positive because the density sum includes the particle itself.
 */
template <int D>
void warm_coefficients(const Particles<D> &p, const std::vector<double> &history,
                       double scale, double weight, bool enabled,
                       std::vector<double> &coefficients) {
    // Reuse the previous pressure solution as an initial guess. A small current
    // compression does not imply small pressure (e.g. resting water). The
    // iterations below can release this guess if it now causes expansion, but
    // only where the particle holding it expands, and only partly per iteration.
    // weight=1 multiplies exactly, so the default reproduces full reuse bitwise.
    for_each_particle(coefficients.size(), [&](std::size_t i) {
        coefficients[i] = enabled && history.size() == coefficients.size()
                              ? weight * (history[i] / (scale * p.density_ratio[i]))
                              : 0.0;
    });
}
template <int D>
void store_history(const Particles<D> &p, const SphOperators<D> &geometry,
                   const std::vector<double> &accumulated, double scale, double min_response,
                   std::vector<double> &history) {
    history.resize(accumulated.size());
    // A weak constraint may acquire large stiffness during this solve. Its
    // applied pressure stays in accumulated until the solve finishes, but it
    // must not become a future warm guess when neighbors return or move closer.
    for_each_particle(history.size(), [&](std::size_t i) {
        history[i] = geometry.constraint_response()[i] > min_response
                         ? scale * p.density_ratio[i] * accumulated[i]
                         : 0.0;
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
                  double initial_contact, const StepStats<D> &step, double tolerance) {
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
void DfsphSolver<D>::retain_particles(const std::vector<std::size_t> &survivors) {
    // A disabled or not-yet-used stage may have no history to remap.
    for (auto *history : {&density_history_, &divergence_history_})
        if (!history->empty())
            retain_entries(*history, survivors);
}

template <int D>
std::size_t DfsphSolver<D>::invalidate_unsupported_history(const SphOperators<D> &geometry) {
    std::size_t cleared = 0;
    const auto &response = geometry.constraint_response();
    // Clear BOTH stages as soon as support is lost. A later rebuild may restore
    // support before that stage runs again; the old guess must already be gone.
    for (std::size_t i = 0; i < response.size(); ++i) {
        if (response[i] > settings_.warm_start_min_response)
            continue;
        for (auto *history : {&density_history_, &divergence_history_})
            if (i < history->size() && (*history)[i] != 0.0) {
                (*history)[i] = 0.0;
                ++cleared;
            }
    }
    return cleared;
}

template <int D>
ProjectionStats DfsphSolver<D>::solve_density(Particles<D> &p, const SphOperators<D> &geometry,
                                              TankBoundaries<D> &walls, double dt, double mass,
                                              StepStats<D> &step, PressureReactions<D> *reactions) {
    require_timestep(dt);
    ProjectionStats stats;
    // Standalone projection callers also get the check. In normal stepping it
    // already ran after rebuild, so no entry is cleared or counted twice.
    step.warm_start_history_resets += invalidate_unsupported_history(geometry);
    const double initial_energy = kinetic_energy(p, mass);
    const double initial_contact = step.contact_kinetic_change;
    std::vector<double> residual(p.velocity.size()), coefficients(p.velocity.size());

    // Retained wall approximation: contact precedes every residual measurement.
    walls.constrain_velocity(p, dt, true, step);
    geometry.update_rates(p);
    density_residual(p, dt, residual, stats);
    stats.initial_mean = stats.final_mean;

    warm_coefficients(p, density_history_, dt, settings_.density_warm_start_scale,
                      settings_.warm_start, coefficients);
    auto accumulated = coefficients;
    // Converted history is applied once, then refined by signed increments.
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
    if (settings_.warm_start)
        store_history(p, geometry, accumulated, dt, settings_.warm_start_min_response, density_history_);
    finish_stats(stats, p, mass, initial_energy, initial_contact, step,
                 settings_.density_tolerance);
    return stats;
}

template <int D>
ProjectionStats DfsphSolver<D>::solve_divergence(Particles<D> &p, const SphOperators<D> &geometry,
                                                 TankBoundaries<D> &walls, double dt, double mass,
                                                 StepStats<D> &step, PressureReactions<D> *reactions) {
    require_timestep(dt);
    ProjectionStats stats;
    step.warm_start_history_resets += invalidate_unsupported_history(geometry);
    const double initial_energy = kinetic_energy(p, mass);
    const double initial_contact = step.contact_kinetic_change;
    std::vector<double> residual(p.velocity.size()), coefficients(p.velocity.size());

    walls.constrain_velocity(p, dt, false, step);
    geometry.update_rates(p);
    divergence_residual(p, dt, residual, stats);
    stats.initial_mean = stats.final_mean;

    warm_coefficients(p, divergence_history_, 1.0, settings_.divergence_warm_start_scale,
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
    if (settings_.warm_start)
        store_history(p, geometry, accumulated, 1.0, settings_.warm_start_min_response, divergence_history_);
    finish_stats(stats, p, mass, initial_energy, initial_contact, step,
                 settings_.divergence_tolerance);
    return stats;
}

// Explicit instantiation for both dimensions.
// The helper templates above are compiled automatically where DfsphSolver<2> calls them.
template class DfsphSolver<2>;
template class DfsphSolver<3>;
} // namespace apple
