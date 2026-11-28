#include "simulation.h"
#include "timestep.h"
#include <chrono>
#include <stdexcept>

namespace apple {
namespace {
Config validated(Config config) {
    config.validate();
    return config;
}
} // namespace
Simulation::Simulation(const Config &config)
    : config_(validated(config)), walls_(config_), operators_(config_, walls_.samples()),
      previous_dt_(config.initial_dt),
      solver_({config.density_tolerance, config.divergence_tolerance, config.relaxation,
               config.min_density_iterations, config.min_divergence_iterations,
               config.max_iterations, config.warm_start}) {

    // Initialize fluid at cell centers; each sample represents spacing squared in area.
    for (std::size_t y = 0; y < config_.ny(); ++y)
        for (std::size_t x = 0; x < config_.nx(); ++x) {
            particles_.position.push_back(config_.block.min +
                                          config_.spacing * Vec2(x + 0.5, y + 0.5));
            particles_.velocity.push_back(config_.initial_velocity);
        }

    // Seed the contact-side history and the geometry used by the first projection.
    refresh_geometry();
}

void Simulation::prepare_geometry() {
    operators_.rebuild(particles_, walls_.samples());
}

void Simulation::refresh_geometry() {
    solver_.reset_history();
    walls_.reset_contacts(particles_.position.size());
    prepare_geometry();
}

void Simulation::update_rates() {
    operators_.update_rates(particles_);
}

ProjectionStats Simulation::project_density(double dt) {
    return solver_.solve_density(particles_, operators_, walls_, dt, config_.mass(), stats_);
}

ProjectionStats Simulation::project_divergence(double dt) {
    return solver_.solve_divergence(particles_, operators_, walls_, dt, config_.mass(), stats_);
}

void Simulation::predict_velocity(const Vec2 &acceleration, double dt) {
    for (auto &velocity : particles_.velocity)
        velocity += dt * acceleration;
}

void Simulation::advect_positions(double dt) {
    for (std::size_t i = 0; i < particles_.position.size(); ++i) {
        const Vec2 previous = particles_.position[i];
        particles_.position[i] += dt * particles_.velocity[i];
        walls_.check_crossing(i, previous, particles_.position[i], stats_);
    }
}

bool Simulation::finished() const {
    return time_ >= config_.duration - 1e-12 * config_.duration;
}

/**
 * @brief Execute the DFSPH density/advection/divergence ordering (Bender & Koschier, 2015).
 */
void Simulation::step() {
    if (finished())
        return;

    const auto start = std::chrono::steady_clock::now();
    stats_ = {};

    // BK15 Algorithm 1, lines 8-12: non-pressure acceleration, CFL, prediction.
    // Gravity is the only force for now; viscosity can contribute at this stage.
    const Vec2 acceleration = config_.gravity;
    stats_.dt = choose_timestep(config_, particles_, time_, previous_dt_, step_count_);
    predict_velocity(acceleration, stats_.dt);

    // Lines 13-15: Algorithm 3 and position integration, using cached geometry.
    stats_.density = project_density(stats_.dt);
    advect_positions(stats_.dt);

    // Lines 16-20: rebuild at the new positions in BOTH modes.
    prepare_geometry();
    if (config_.divergence_correction) {
        // Full DFSPH: Algorithm 2 corrects velocities AND applies post-advection
        // wall contact internally. Keep this path unchanged.
        stats_.divergence = project_divergence(stats_.dt);
    } else {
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

    // Reject invalid state, then commit the clock and timing diagnostics.
    for (const auto &v : particles_.velocity)
        if (!v.allFinite())
            throw std::runtime_error("Non-finite velocity");
    time_ += stats_.dt;
    previous_dt_ = stats_.dt;
    ++step_count_;
    stats_.wall_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

double Simulation::kinetic_energy() const {
    return apple::kinetic_energy(particles_, config_.mass());
}

/**
 * @brief Evaluate gravitational potential relative to the tank lower corner.
 */
double Simulation::potential_energy() const {
    double sum = 0.0;
    for (const auto &p : particles_.position)
        sum -= config_.mass() * config_.gravity.dot(p - config_.tank.min);
    return sum;
}
} // namespace apple
