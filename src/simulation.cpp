#include "simulation.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace apple {

/**
 * @brief Initialize particle and wall state before the first step.
 */
Simulation::Simulation(const Config &config)
    : config_(config), kernel_(config.support_radius), fluid_grid_(config.support_radius),
      boundary_grid_(config.support_radius), previous_dt_(config.initial_dt) {
    config_.validate();

    // Initialize fluid at cell centers; each sample represents spacing squared in area.
    for (std::size_t y = 0; y < config_.ny(); ++y)
        for (std::size_t x = 0; x < config_.nx(); ++x) {
            particles_.position.push_back(config_.block.min +
                                          config_.spacing * Vec2(x + 0.5, y + 0.5));
            particles_.velocity.push_back(config_.initial_velocity);
        }

    // Seed the contact-side history and the geometry used by the first projection.
    wall_side_.assign(particles_.position.size(), {1, 1, -1});
    initialize_boundaries();
    refresh_geometry();
}

/**
 * @brief Sample a thick regular wall lattice using rest-area quadrature.
 */
void Simulation::initialize_boundaries() {
    // Lattice centers lie half a spacing outside the walls. Fill corners once.
    const double spacing = config_.spacing;
    const int layers = static_cast<int>(std::ceil(kernel_.radius() / spacing));
    const int tank_columns =
        static_cast<int>(std::ceil((config_.tank.max.x() - config_.tank.min.x()) / spacing));
    const int tank_rows =
        static_cast<int>(std::ceil((config_.tank.max.y() - config_.tank.min.y()) / spacing));

    // Extend the bottom below the fluid and across both lower corners.
    for (int y = -layers; y < 0; ++y)
        for (int x = -layers; x < tank_columns + layers; ++x)
            boundaries_.position.push_back(config_.tank.min + spacing * Vec2(x + 0.5, y + 0.5));

    // Add the left and right sides; no samples close the top.
    for (int y = 0; y < tank_rows; ++y)
        for (int layer = 0; layer < layers; ++layer) {
            const double row_height = config_.tank.min.y() + spacing * (y + 0.5);
            boundaries_.position.emplace_back(config_.tank.min.x() - spacing * (layer + 0.5),
                                              row_height);
            boundaries_.position.emplace_back(config_.tank.max.x() + spacing * (layer + 0.5),
                                              row_height);
        }

    // Multilayer regular lattice quadrature, NOT Akinci surface-volume weights.
    // Applying surface normalization to a thick lattice overfills wall support.
    boundaries_.area.assign(boundaries_.position.size(), config_.area());
    boundary_grid_.build(boundaries_.position);
}

/**
 * @brief Prepare position-dependent SPH quantities shared by both projections.
 */
void Simulation::refresh_geometry() {
    const auto &positions = particles_.position;
    const std::size_t particle_count = positions.size();

    // Rebuild the moving-fluid search grid and resize the per-particle caches.
    fluid_grid_.build(positions);
    fluid_neighbors_.resize(particle_count);
    boundary_neighbors_.resize(particle_count);
    fluid_gradients_.resize(particle_count);
    particles_.density_ratio.resize(particle_count);
    particles_.density_rate.resize(particle_count);
    particles_.divergence.resize(particle_count);
    inverse_diagonal_.resize(particle_count);
    gradient_sum_.resize(particle_count);

    // Cache density sums and the local response of density to velocity corrections.
    for (std::size_t i = 0; i < particle_count; ++i) {
        fluid_neighbors_[i] = fluid_grid_.query(positions[i], positions);
        boundary_neighbors_[i] = boundary_grid_.query(positions[i], boundaries_.position);
        auto &gradients = fluid_gradients_[i];
        gradients.clear();
        double density_ratio = 0.0, fluid_gradient_squared_sum = 0.0;
        Vec2 total_gradient = Vec2::Zero();

        // Fluid samples contribute to density and to both terms of the projection diagonal.
        for (auto j : fluid_neighbors_[i]) {
            density_ratio += config_.area() * kernel_.value((positions[i] - positions[j]).norm());
            if (i == j)
                continue;
            const Vec2 gradient = config_.area() * kernel_.gradient(positions[i] - positions[j]);
            gradients.push_back({j, gradient});
            total_gradient += gradient;
            fluid_gradient_squared_sum += gradient.squaredNorm();
        }

        // Stationary wall samples supply kernel support but have no velocity unknowns.
        for (auto b : boundary_neighbors_[i]) {
            density_ratio += boundaries_.area[b] *
                             kernel_.value((positions[i] - boundaries_.position[b]).norm());
            total_gradient +=
                boundaries_.area[b] * kernel_.gradient(positions[i] - boundaries_.position[b]);
        }

        // Store the rest-density-normalized estimate and guard singular neighborhoods.
        particles_.density_ratio[i] = density_ratio;
        gradient_sum_[i] = total_gradient;
        // BK15 Eq. 8 in rest-volume form. Fixed boundaries have no velocity DOFs,
        // so they enter the sum gradient but NOT neighbor_squared_sum.
        const double diagonal = total_gradient.squaredNorm() + fluid_gradient_squared_sum;
        const double diagonal_threshold = 1e-12 / (config_.spacing * config_.spacing);
        inverse_diagonal_[i] = diagonal > diagonal_threshold ? 1.0 / diagonal : 0.0;
    }

    // Positions changed, so refresh the velocity-dependent diagnostic fields as well.
    update_rates();
}

/**
 * @brief Evaluate the continuity equation with stationary wall velocities.
 */
void Simulation::update_rates() {
    const auto &velocities = particles_.velocity;
    for (std::size_t i = 0; i < velocities.size(); ++i) {
        // Includes stationary boundary terms because gradient_sum includes walls.
        double normalized_density_rate = velocities[i].dot(gradient_sum_[i]);
        for (const auto &neighbor_gradient : fluid_gradients_[i])
            normalized_density_rate -=
                velocities[neighbor_gradient.index].dot(neighbor_gradient.value);
        particles_.density_rate[i] = normalized_density_rate; // (D rho / Dt) / rho_0 [1/s]
        particles_.divergence[i] =
            -normalized_density_rate / std::max(particles_.density_ratio[i], 1e-12);
    }
}

/**
 * @brief Solve a compression constraint with fixed geometry and iterative velocity corrections.
 */
ProjectionStats Simulation::project(double dt, bool correct_density) {
    ProjectionStats stats;
    const double initial_kinetic_energy = kinetic_energy();
    const double initial_contact_change = stats_.contact_kinetic_change;
    const std::size_t particle_count = particles_.position.size();
    std::vector<double> residuals(particle_count), coefficients(particle_count);
    std::vector<bool> eligible(particle_count);
    const int min_iterations =
        correct_density ? config_.min_density_iterations : config_.min_divergence_iterations;
    const double tolerance =
        correct_density ? config_.density_tolerance : config_.divergence_tolerance;

    // Density correction considers all particles; divergence skips sparse fluid neighborhoods.
    for (std::size_t i = 0; i < particle_count; ++i) {
        eligible[i] = correct_density || static_cast<int>(fluid_gradients_[i].size()) >=
                                             config_.min_divergence_neighbors;
        if (eligible[i])
            ++stats.eligible;
    }

    // Reapply contact, then measure the current compression-only residual.
    auto evaluate_residuals = [&]() {
        constrain_wall_velocity(dt, correct_density);
        update_rates();
        double residual_sum = 0.0, max = 0.0;

        // Measure predicted density excess or normalized density-rate excess.
        for (std::size_t i = 0; i < particle_count; ++i) {
            const double constraint_error =
                dt * particles_.density_rate[i] +
                (correct_density ? particles_.density_ratio[i] - 1.0 : 0.0);
            residuals[i] = eligible[i] ? std::max(constraint_error, 0.0) : 0.0;
            residual_sum += residuals[i];
            max = std::max(max, residuals[i]);
        }
        stats.final_mean = stats.eligible ? residual_sum / stats.eligible : 0.0;
        stats.final_max = max;
    };

    // Cold-start the solve; no pressure history is carried from earlier timesteps.
    evaluate_residuals();
    stats.initial_mean = stats.final_mean;
    while (stats.iterations < config_.max_iterations &&
           (stats.iterations < min_iterations || stats.final_mean > tolerance)) {
        // Jacobi: evaluate all coefficients before changing any velocities.
        for (std::size_t i = 0; i < particle_count; ++i)
            coefficients[i] = config_.relaxation * residuals[i] * inverse_diagonal_[i] / dt;

        // Apply local and neighboring pressure contributions with all coefficients fixed.
        for (std::size_t i = 0; i < particle_count; ++i) {
            Vec2 correction = coefficients[i] * gradient_sum_[i];
            for (const auto &g : fluid_gradients_[i])
                correction += coefficients[g.index] * g.value;
            particles_.velocity[i] -= correction;
        }

        // Measure the updated state before testing the stopping criterion again.
        ++stats.iterations;
        evaluate_residuals();
    }

    // Report the achieved residual and separate the contact subset of the energy change.
    stats.converged = stats.final_mean <= tolerance;
    stats.kinetic_change = kinetic_energy() - initial_kinetic_energy;
    stats.contact_kinetic_change = stats_.contact_kinetic_change - initial_contact_change;
    return stats;
}

/**
 * @brief Select predicted-density correction in the shared projection loop.
 */
ProjectionStats Simulation::project_density(double dt) {
    return project(dt, true);
}

/**
 * @brief Select density-rate correction in the shared projection loop.
 */
ProjectionStats Simulation::project_divergence(double dt) {
    return project(dt, false);
}

/**
 * @brief Apply finite-wall contact and account for its external impulses and energy changes.
 */
void Simulation::constrain_wall_velocity(double dt, bool before_advection) {
    // Explicit frictionless, zero-restitution contact. Boundary SPH support alone
    // cannot prevent an under-dense free-surface particle from entering a wall.
    // Constrain velocities, never clip positions after integration.
    for (std::size_t i = 0; i < particles_.position.size(); ++i) {
        const Vec2 &position = particles_.position[i];
        Vec2 &velocity = particles_.velocity[i];
        const Vec2 velocity_before = velocity;
        const double contact_tolerance = 1e-10 * config_.spacing;

        // Keep the approach side across roundoff at contact and legitimate spills over the rim.
        auto constrain_segment = [&](int wall_id, int axis, double wall_coordinate,
                                     double segment_min, double segment_max) {
            const double distance = position[axis] - wall_coordinate;
            if (std::abs(distance) > contact_tolerance)
                wall_side_[i][wall_id] = distance > 0.0 ? 1 : -1;
            const int side = wall_side_[i][wall_id];

            // Before moving particles, cap the normal component at the swept contact location.
            if (before_advection) {
                if (side * velocity[axis] >= 0.0)
                    return;
                if (std::abs(distance) <= contact_tolerance &&
                    position[1 - axis] >= segment_min - contact_tolerance &&
                    position[1 - axis] <= segment_max + contact_tolerance) {
                    velocity[axis] = 0.0;
                    return;
                }
                const double hit_time = -distance / velocity[axis];
                if (hit_time < 0.0 || hit_time > dt)
                    return;
                const double tangential_position =
                    position[1 - axis] + std::max(hit_time, 0.0) * velocity[1 - axis];
                if (tangential_position >= segment_min - contact_tolerance &&
                    tangential_position <= segment_max + contact_tolerance)
                    velocity[axis] = -distance / dt;

            } else if (std::abs(distance) <= contact_tolerance &&
                       position[1 - axis] >= segment_min - contact_tolerance &&
                       position[1 - axis] <= segment_max + contact_tolerance &&
                       side * velocity[axis] < 0.0) {
                // After advection, suppress inward velocity only at existing contacts.
                velocity[axis] = 0.0;
            }
        };
        // Two passes account for a tangential change from the other wall at corners.
        for (int pass = 0; pass < 2; ++pass) {
            constrain_segment(0, 1, config_.tank.min.y(), config_.tank.min.x(),
                              config_.tank.max.x());
            constrain_segment(1, 0, config_.tank.min.x(), config_.tank.min.y(),
                              config_.tank.max.y());
            constrain_segment(2, 0, config_.tank.max.x(), config_.tank.min.y(),
                              config_.tank.max.y());
        }

        // Log only the velocity change caused by this explicit wall constraint.
        if ((velocity - velocity_before).squaredNorm() > 0.0) {
            ++stats_.wall_contacts;
            stats_.contact_kinetic_change +=
                0.5 * config_.mass() * (velocity.squaredNorm() - velocity_before.squaredNorm());
            stats_.contact_impulse += config_.mass() * (velocity - velocity_before);
        }
    }
}

/**
 * @brief Limit particle travel and acceleration in adaptive mode, then respect the end time.
 */
double Simulation::choose_dt() const {
    double dt = config_.initial_dt;

    // A fixed run retains initial_dt; an adaptive run also limits growth and motion.
    if (config_.adaptive) {
        double max_speed = 0.0;
        for (const auto &v : particles_.velocity)
            max_speed = std::max(max_speed, v.norm());
        const double velocity_bound = config_.cfl * config_.spacing / std::max(max_speed, 1e-12);
        const double acceleration_bound =
            std::sqrt(config_.cfl * config_.spacing / std::max(config_.gravity.norm(), 1e-12));
        dt = std::min({step_count_ == 0 ? config_.initial_dt : 1.1 * previous_dt_, config_.max_dt,
                       velocity_bound, acceleration_bound});
        if (dt < config_.min_dt)
            throw std::runtime_error("Stability bound requires timestep below min_dt");
    }

    // The final partial step may be shorter than the configured adaptive minimum.
    return std::min(dt, config_.duration - time_);
}

/**
 * @brief Allow a small relative clock tolerance at the requested end time.
 */
bool Simulation::finished() const {
    return time_ >= config_.duration - 1e-12 * config_.duration;
}

/**
 * @brief Execute the DFSPH density/advection/divergence ordering (Bender & Koschier, 2015).
 */
void Simulation::step() {
    if (finished())
        return;

    // Start a fresh diagnostics record and predict velocity from non-pressure acceleration.
    const auto start = std::chrono::steady_clock::now();
    stats_ = {};
    stats_.dt = choose_dt();
    for (auto &v : particles_.velocity)
        v += stats_.dt * config_.gravity;

    // Correct predicted compression before using velocities to advance positions.
    stats_.density = project_density(stats_.dt);

    // Advect fluid and independently detect crossings of finite wall segments.
    for (std::size_t i = 0; i < particles_.position.size(); ++i) {
        const Vec2 previous_position = particles_.position[i];
        particles_.position[i] += stats_.dt * particles_.velocity[i];
        const Vec2 &next_position = particles_.position[i];
        auto check_crossing = [&](int id, int axis, double wall, double lo, double hi) {
            const double previous_distance = previous_position[axis] - wall,
                         next_distance = next_position[axis] - wall;
            const double eps = 1e-10 * config_.spacing;
            if (std::abs(previous_distance) <= eps) {
                if (wall_side_[i][id] * next_distance >= -eps)
                    return;
            } else if (previous_distance * next_distance >= 0.0 || std::abs(next_distance) <= eps) {
                return;
            }
            const double crossing_fraction =
                std::clamp(-previous_distance / (next_distance - previous_distance), 0.0, 1.0);
            const double crossing_coordinate =
                previous_position[1 - axis] +
                crossing_fraction * (next_position[1 - axis] - previous_position[1 - axis]);
            if (crossing_coordinate >= lo && crossing_coordinate <= hi)
                stats_.wall_crossing_depth =
                    std::max(stats_.wall_crossing_depth, std::abs(next_distance));
        };
        check_crossing(0, 1, config_.tank.min.y(), config_.tank.min.x(), config_.tank.max.x());
        check_crossing(1, 0, config_.tank.min.x(), config_.tank.min.y(), config_.tank.max.y());
        check_crossing(2, 0, config_.tank.max.x(), config_.tank.min.y(), config_.tank.max.y());
    }

    // New positions require fresh SPH geometry before correcting density change rates.
    refresh_geometry();
    stats_.divergence = project_divergence(stats_.dt);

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

/**
 * @brief Sum kinetic energy of all fluid particles, including any outside the tank.
 */
double Simulation::kinetic_energy() const {
    double sum = 0.0;
    for (const auto &v : particles_.velocity)
        sum += 0.5 * config_.mass() * v.squaredNorm();
    return sum;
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
