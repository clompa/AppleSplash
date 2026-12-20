#include "simulation.h"
#include "scene_initialization.h"
#include "rigid_geometry.h"
#include "timestep.h"
#include "water_state.h"
#include <chrono>
#include <numeric>
#include <stdexcept>

namespace apple {
namespace {
template <int D> Config<D> validated(Config<D> config) {
    config.validate();
    return config;
}
} // namespace
template <int D>
Simulation<D>::Simulation(const Config<D> &config)
    : config_(validated(config)), boundaries_(config_), walls_(config_),
      operators_(config_, boundaries_.samples()),
      previous_dt_(config.initial_dt),
      solver_({config.density_tolerance, config.divergence_tolerance, config.relaxation,
               config.min_density_iterations, config.min_divergence_iterations,
               config.max_iterations, config.warm_start, config.warm_start_min_response}) {

    if (!config_.water_state.empty()) {
        // A new physical experiment: keep loaded velocities, but start at t=0.
        particles_ = read_water_state<D>(config_.water_state, config_);
    } else {
        particles_.position = sample_initial_fluid(config_);
        particles_.velocity.assign(particles_.position.size(), config_.initial_velocity);
        particles_.id.resize(particles_.position.size());
        std::iota(particles_.id.begin(), particles_.id.end(), std::size_t{0});
    }

    // Seed the contact-side history and the geometry used by the first projection.
    refresh_geometry();
}

template <int D> void Simulation<D>::prepare_geometry() {
    operators_.rebuild(particles_, boundaries_.samples());
    // Geometry may lose and regain support between projections (e.g. a moving
    // body or a spray particle). Forget stale pressure at the loss, not only
    // when the next solve happens to inspect its now-restored neighborhood.
    stats_.warm_start_history_resets += solver_.invalidate_unsupported_history(operators_);
}

template <int D> void Simulation<D>::refresh_geometry() {
    solver_.reset_history();
    walls_.reset_contacts(particles_.position.size());
    prepare_geometry();
    stats_.density_pressure.reset(boundaries_.bodies());
    stats_.divergence_pressure.reset(boundaries_.bodies());
}

template <int D> void Simulation<D>::update_rates() {
    operators_.update_rates(particles_);
}

template <int D> ProjectionStats Simulation<D>::project_density(double dt) {
    // Each public projection starts one ledger; iterations accumulate inside it.
    stats_.density_pressure.reset(boundaries_.bodies());
    return solver_.solve_density(particles_, operators_, walls_, dt, config_.mass(), stats_,
                                 &stats_.density_pressure);
}

template <int D> ProjectionStats Simulation<D>::project_divergence(double dt) {
    stats_.divergence_pressure.reset(boundaries_.bodies());
    return solver_.solve_divergence(particles_, operators_, walls_, dt, config_.mass(), stats_,
                                    &stats_.divergence_pressure);
}

template <int D>
void Simulation<D>::predict_velocity(const Vec<D> &acceleration, double dt) {
    for (auto &velocity : particles_.velocity)
        velocity += dt * acceleration;
}

template <int D> void Simulation<D>::advect_positions(double dt) {
    for (std::size_t i = 0; i < particles_.position.size(); ++i) {
        const Vec<D> previous = particles_.position[i];
        particles_.position[i] += dt * particles_.velocity[i];
        walls_.check_crossing(i, previous, particles_.position[i], stats_);
    }
}

template <int D> bool Simulation<D>::finished() const {
    return time_ >= config_.duration - 1e-12 * config_.duration;
}

/** Complete both pressure stages and body coupling before changing fluid topology. */
template <int D> void Simulation<D>::remove_escaped_particles() {
    auto removal = find_particle_removal(particles_, config_.particle_removal,
                                        config_.mass(), config_.gravity, config_.tank.min);
    if (removal.events.empty())
        return;

    // ONE new-to-old mapping keeps private histories attached to the same IDs.
    // Do not call refresh_geometry(): that intentionally clears all warm guesses.
    retain_particles(particles_, removal.survivors);
    solver_.retain_particles(removal.survivors);
    walls_.retain_particles(removal.survivors);
    removed_.add(removal.totals);
    stats_.particle_removal = std::move(removal);

    // Cached neighbors use old array indices. Rebuild, then let the usual support
    // check invalidate only guesses whose remaining constraint lost its response.
    prepare_geometry();
}

/**
 * @brief Execute the DFSPH density/advection/divergence ordering (Bender & Koschier, 2015).
 */
template <int D> void Simulation<D>::step() {
    if (finished())
        return;

    const auto start = std::chrono::steady_clock::now();
    stats_ = {};
    // Retain physical start poses for endpoint-entry diagnostics. This is a
    // measurement only; no fluid particle is projected against the object.
    std::vector<bool> initially_inside(particles_.position.size(), false);
    if (!config_.objects.empty()) {
        const auto object = object_at_pose(config_.objects[0], boundaries_.bodies()[1]);
        for (std::size_t i = 0; i < particles_.position.size(); ++i)
            initially_inside[i] = object_distance_below(particles_.position[i], object, 0.0);
    }

    // BK15 Algorithm 1, lines 8-12: non-pressure acceleration, CFL, prediction.
    // Non-pressure terms: gravity, then XSPH viscosity (off when xsph_epsilon is 0).
    const Vec<D> acceleration = config_.gravity;
    stats_.dt = choose_timestep(config_, particles_, time_, previous_dt_, step_count_,
                                boundaries_.bodies());
    predict_velocity(acceleration, stats_.dt);
    // XSPH smooths velocity differences only, so its order relative to uniform gravity
    // does not matter. Neighbours and density ratios come from the last rebuild at these
    // same positions. With epsilon * sum_j w_ij <= 1 each new velocity is a weighted
    // average of old ones, so max |v| cannot grow and the CFL dt chosen above stays valid. It runs before the pressure solves, which then correct the
    // smoothed velocities, and it is fluid-only, so no body reaction is needed.
    operators_.apply_xsph(particles_, config_.xsph_epsilon);

    // Prediction changes boundary velocities, not positions or Akinci weights.
    // Reuse geometry from initialization/the preceding step's final rebuild.
    // Density projection updates rates from these velocities before its residual.
    // This preserves warm histories: it is not an arbitrary state reset.
    if (boundaries_.predict_dynamics(acceleration, stats_.dt))
        operators_.refresh_boundary_velocities(boundaries_.samples());

    // Lines 13-15: Algorithm 3 and position integration, using cached geometry.
    stats_.density = project_density(stats_.dt);
    advect_positions(stats_.dt);

    // Advance prescribed geometry to the SAME end time as the advected fluid.
    // Kinematic bodies use an end pose for divergence, as before. Dynamic poses
    // stay at the start pose until all pressure reactions have been measured.
    boundaries_.set_time(time_ + stats_.dt);

    // Lines 16-20: rebuild geometry/normalization at the end pose in BOTH modes.
    prepare_geometry();
    if (config_.divergence_correction) {
        // Full DFSPH: Algorithm 2 corrects velocities AND applies post-advection
        // wall contact internally. Keep this path unchanged.
        stats_.divergence = project_divergence(stats_.dt);
    } else {
        // Keep an explicit zero ledger at the end pose: skipped divergence pressure
        // contributes nothing, even if standalone tank contact changes momentum.
        stats_.divergence_pressure.reset(boundaries_.bodies());
        // Density-only variant: skip divergence PRESSURE, but retain wall contact.
        // The divergence solver normally applies this contact itself; skipping its
        // call must not remove that wall protection. With no pressure updates in
        // between, one contact application suffices here.
        const double contact_before = stats_.contact_kinetic_change;
        walls_.constrain_velocity(particles_, stats_.dt, false, stats_);
        stats_.post_advection_contact_kinetic_change =
            stats_.contact_kinetic_change - contact_before;

        // Disabling correction must not disable measurement: refresh rates after
        // contact so recorded per-particle divergence reflects the final velocities.
        update_rates();
    }

    // Two-way, sequential pressure coupling: apply the opposite fluid impulses,
    // then let Bullet integrate gravity, motion and rigid contact for the SAME dt.
    // Rebuild at its FINAL pose for recorded fields and the following timestep.
    // Stored projection residuals still describe their frozen solve geometry;
    // these refreshed field rates are not an extra convergence claim.
    if (boundaries_.finish_dynamics(stats_.density_pressure, stats_.divergence_pressure, stats_.dt,
                                     stats_.rigid_contact))
        prepare_geometry();

    // Count newly inside fluid CENTERS at step endpoints, using physical geometry.
    // This is not a claim to detect every enter-and-exit between samples in time.
    if (!config_.objects.empty()) {
        const auto object = object_at_pose(config_.objects[0], boundaries_.bodies()[1]);
        for (std::size_t i = 0; i < particles_.position.size(); ++i)
            if (!initially_inside[i] && object_distance_below(particles_.position[i], object, 0.0))
                ++stats_.fluid_object_entered;
    }

    // Reject invalid state, then commit the clock and timing diagnostics.
    for (const auto &v : particles_.velocity)
        if (!v.allFinite())
            throw std::runtime_error("Non-finite velocity");
    remove_escaped_particles();
    time_ += stats_.dt;
    previous_dt_ = stats_.dt;
    ++step_count_;
    stats_.wall_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

template <int D> double Simulation<D>::kinetic_energy() const {
    return apple::kinetic_energy(particles_, config_.mass());
}

/**
 * @brief Evaluate gravitational potential relative to the tank lower corner.
 */
template <int D> double Simulation<D>::potential_energy() const {
    double sum = 0.0;
    for (const auto &p : particles_.position)
        sum -= config_.mass() * config_.gravity.dot(p - config_.tank.min);
    return sum;
}

// Identical particle lifetime and DFSPH ordering in both dimensions.
template class Simulation<2>;
template class Simulation<3>;
} // namespace apple
