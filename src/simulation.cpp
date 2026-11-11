#include "simulation.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace apple {
Simulation::Simulation(const Config &config)
    : config_(config), kernel_(config.support_radius), fluid_grid_(config.support_radius),
      boundary_grid_(config.support_radius), previous_dt_(config.initial_dt) {
    config_.validate();
    for (std::size_t y = 0; y < config_.ny(); ++y)
        for (std::size_t x = 0; x < config_.nx(); ++x) {
            particles_.position.push_back(config_.block.min +
                                          config_.spacing * Vec2(x + 0.5, y + 0.5));
            particles_.velocity.push_back(config_.initial_velocity);
        }
    wall_side_.assign(particles_.position.size(), {1, 1, -1});
    initialize_boundaries();
    refresh_geometry();
}
void Simulation::initialize_boundaries() {
    // Lattice centers lie half a spacing outside the walls. Fill corners once.
    const double d = config_.spacing;
    const int layers = static_cast<int>(std::ceil(kernel_.radius() / d));
    const int nx = static_cast<int>(std::ceil((config_.tank.max.x() - config_.tank.min.x()) / d));
    const int ny = static_cast<int>(std::ceil((config_.tank.max.y() - config_.tank.min.y()) / d));
    for (int y = -layers; y < 0; ++y)
        for (int x = -layers; x < nx + layers; ++x)
            boundaries_.position.push_back(config_.tank.min + d * Vec2(x + 0.5, y + 0.5));
    for (int y = 0; y < ny; ++y)
        for (int layer = 0; layer < layers; ++layer) {
            const double py = config_.tank.min.y() + d * (y + 0.5);
            boundaries_.position.emplace_back(config_.tank.min.x() - d * (layer + 0.5), py);
            boundaries_.position.emplace_back(config_.tank.max.x() + d * (layer + 0.5), py);
        }
    // Multilayer regular lattice quadrature, NOT Akinci surface-volume weights.
    // Applying surface normalization to a thick lattice overfills wall support.
    boundaries_.area.assign(boundaries_.position.size(), config_.area());
    boundary_grid_.build(boundaries_.position);
}
void Simulation::refresh_geometry() {
    const auto &x = particles_.position;
    const std::size_t n = x.size();
    fluid_grid_.build(x);
    fluid_neighbors_.resize(n);
    boundary_neighbors_.resize(n);
    fluid_gradients_.resize(n);
    particles_.density_ratio.resize(n);
    particles_.density_rate.resize(n);
    particles_.divergence.resize(n);
    inverse_diagonal_.resize(n);
    gradient_sum_.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        fluid_neighbors_[i] = fluid_grid_.query(x[i], x);
        boundary_neighbors_[i] = boundary_grid_.query(x[i], boundaries_.position);
        auto &gradients = fluid_gradients_[i];
        gradients.clear();
        double density = 0.0, neighbor_squared_sum = 0.0;
        Vec2 sum = Vec2::Zero();
        for (auto j : fluid_neighbors_[i]) {
            density += config_.area() * kernel_.value((x[i] - x[j]).norm());
            if (i == j)
                continue;
            const Vec2 gradient = config_.area() * kernel_.gradient(x[i] - x[j]);
            gradients.push_back({j, gradient});
            sum += gradient;
            neighbor_squared_sum += gradient.squaredNorm();
        }
        for (auto b : boundary_neighbors_[i]) {
            density += boundaries_.area[b] * kernel_.value((x[i] - boundaries_.position[b]).norm());
            sum += boundaries_.area[b] * kernel_.gradient(x[i] - boundaries_.position[b]);
        }
        particles_.density_ratio[i] = density;
        gradient_sum_[i] = sum;
        // BK15 Eq. 8 in rest-volume form. Fixed boundaries have no velocity DOFs,
        // so they enter the sum gradient but NOT neighbor_squared_sum.
        const double diagonal = sum.squaredNorm() + neighbor_squared_sum;
        const double floor = 1e-12 / (config_.spacing * config_.spacing);
        inverse_diagonal_[i] = diagonal > floor ? 1.0 / diagonal : 0.0;
    }
    update_rates();
}
void Simulation::update_rates() {
    const auto &v = particles_.velocity;
    for (std::size_t i = 0; i < v.size(); ++i) {
        // Includes stationary boundary terms because gradient_sum includes walls.
        double rate = v[i].dot(gradient_sum_[i]);
        for (const auto &g : fluid_gradients_[i])
            rate -= v[g.index].dot(g.value);
        particles_.density_rate[i] = rate; // (D rho / Dt) / rho_0 [1/s]
        particles_.divergence[i] = -rate / std::max(particles_.density_ratio[i], 1e-12);
    }
}
ProjectionStats Simulation::project(double dt, bool density) {
    ProjectionStats stats;
    const double before = kinetic_energy();
    const double contact_before = stats_.contact_kinetic_change;
    const std::size_t n = particles_.position.size();
    std::vector<double> residual(n), coefficient(n);
    std::vector<bool> eligible(n);
    const int minimum =
        density ? config_.min_density_iterations : config_.min_divergence_iterations;
    const double tolerance = density ? config_.density_tolerance : config_.divergence_tolerance;
    for (std::size_t i = 0; i < n; ++i) {
        eligible[i] = density || static_cast<int>(fluid_gradients_[i].size()) >=
                                     config_.min_divergence_neighbors;
        if (eligible[i])
            ++stats.eligible;
    }
    auto evaluate = [&]() {
        constrain_wall_velocity(dt, density);
        update_rates();
        double sum = 0.0, max = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const double predicted = dt * particles_.density_rate[i] +
                                     (density ? particles_.density_ratio[i] - 1.0 : 0.0);
            residual[i] = eligible[i] ? std::max(predicted, 0.0) : 0.0;
            sum += residual[i];
            max = std::max(max, residual[i]);
        }
        stats.final_mean = stats.eligible ? sum / stats.eligible : 0.0;
        stats.final_max = max;
    };
    evaluate();
    stats.initial_mean = stats.final_mean;
    while (stats.iterations < config_.max_iterations &&
           (stats.iterations < minimum || stats.final_mean > tolerance)) {
        // Jacobi: evaluate all coefficients before changing any velocities.
        for (std::size_t i = 0; i < n; ++i)
            coefficient[i] = config_.relaxation * residual[i] * inverse_diagonal_[i] / dt;
        for (std::size_t i = 0; i < n; ++i) {
            Vec2 correction = coefficient[i] * gradient_sum_[i];
            for (const auto &g : fluid_gradients_[i])
                correction += coefficient[g.index] * g.value;
            particles_.velocity[i] -= correction;
        }
        ++stats.iterations;
        evaluate();
    }
    stats.converged = stats.final_mean <= tolerance;
    stats.kinetic_change = kinetic_energy() - before;
    stats.contact_kinetic_change = stats_.contact_kinetic_change - contact_before;
    return stats;
}
ProjectionStats Simulation::project_density(double dt) {
    return project(dt, true);
}
ProjectionStats Simulation::project_divergence(double dt) {
    return project(dt, false);
}
void Simulation::constrain_wall_velocity(double dt, bool before_advection) {
    // Explicit frictionless, zero-restitution contact. Boundary SPH support alone
    // cannot prevent an under-dense free-surface particle from entering a wall.
    // Constrain velocities, never clip positions after integration.
    for (std::size_t i = 0; i < particles_.position.size(); ++i) {
        const Vec2 &x = particles_.position[i];
        Vec2 &v = particles_.velocity[i];
        const Vec2 old = v;
        const double eps = 1e-10 * config_.spacing;
        auto wall = [&](int id, int axis, double plane, double lo, double hi) {
            const double distance = x[axis] - plane;
            if (std::abs(distance) > eps)
                wall_side_[i][id] = distance > 0.0 ? 1 : -1;
            const int side = wall_side_[i][id];
            if (before_advection) {
                if (side * v[axis] >= 0.0)
                    return;
                if (std::abs(distance) <= eps && x[1 - axis] >= lo - eps &&
                    x[1 - axis] <= hi + eps) {
                    v[axis] = 0.0;
                    return;
                }
                const double hit_time = -distance / v[axis];
                if (hit_time < 0.0 || hit_time > dt)
                    return;
                const double tangent = x[1 - axis] + std::max(hit_time, 0.0) * v[1 - axis];
                if (tangent >= lo - eps && tangent <= hi + eps)
                    v[axis] = -distance / dt;
            } else if (std::abs(distance) <= eps && x[1 - axis] >= lo - eps &&
                       x[1 - axis] <= hi + eps && side * v[axis] < 0.0) {
                v[axis] = 0.0;
            }
        };
        // Two passes account for a tangential change from the other wall at corners.
        for (int pass = 0; pass < 2; ++pass) {
            wall(0, 1, config_.tank.min.y(), config_.tank.min.x(), config_.tank.max.x());
            wall(1, 0, config_.tank.min.x(), config_.tank.min.y(), config_.tank.max.y());
            wall(2, 0, config_.tank.max.x(), config_.tank.min.y(), config_.tank.max.y());
        }
        if ((v - old).squaredNorm() > 0.0) {
            ++stats_.wall_contacts;
            stats_.contact_kinetic_change +=
                0.5 * config_.mass() * (v.squaredNorm() - old.squaredNorm());
            stats_.contact_impulse += config_.mass() * (v - old);
        }
    }
}
double Simulation::choose_dt() const {
    double dt = config_.initial_dt;
    if (config_.adaptive) {
        double speed = 0.0;
        for (const auto &v : particles_.velocity)
            speed = std::max(speed, v.norm());
        const double velocity_bound = config_.cfl * config_.spacing / std::max(speed, 1e-12);
        const double acceleration_bound =
            std::sqrt(config_.cfl * config_.spacing / std::max(config_.gravity.norm(), 1e-12));
        dt = std::min({step_count_ == 0 ? config_.initial_dt : 1.1 * previous_dt_, config_.max_dt,
                       velocity_bound, acceleration_bound});
        if (dt < config_.min_dt)
            throw std::runtime_error("Stability bound requires timestep below min_dt");
    }
    return std::min(dt, config_.duration - time_);
}
bool Simulation::finished() const {
    return time_ >= config_.duration - 1e-12 * config_.duration;
}
void Simulation::step() {
    if (finished())
        return;
    const auto start = std::chrono::steady_clock::now();
    stats_ = {};
    stats_.dt = choose_dt();
    for (auto &v : particles_.velocity)
        v += stats_.dt * config_.gravity;
    stats_.density = project_density(stats_.dt);
    for (std::size_t i = 0; i < particles_.position.size(); ++i) {
        const Vec2 old = particles_.position[i];
        particles_.position[i] += stats_.dt * particles_.velocity[i];
        const Vec2 &next = particles_.position[i];
        auto crossing = [&](int id, int axis, double wall, double lo, double hi) {
            const double a = old[axis] - wall, b = next[axis] - wall;
            const double eps = 1e-10 * config_.spacing;
            if (std::abs(a) <= eps) {
                if (wall_side_[i][id] * b >= -eps)
                    return;
            } else if (a * b >= 0.0 || std::abs(b) <= eps) {
                return;
            }
            const double t = std::clamp(-a / (b - a), 0.0, 1.0);
            const double tangent = old[1 - axis] + t * (next[1 - axis] - old[1 - axis]);
            if (tangent >= lo && tangent <= hi)
                stats_.wall_crossing_depth = std::max(stats_.wall_crossing_depth, std::abs(b));
        };
        crossing(0, 1, config_.tank.min.y(), config_.tank.min.x(), config_.tank.max.x());
        crossing(1, 0, config_.tank.min.x(), config_.tank.min.y(), config_.tank.max.y());
        crossing(2, 0, config_.tank.max.x(), config_.tank.min.y(), config_.tank.max.y());
    }
    refresh_geometry();
    stats_.divergence = project_divergence(stats_.dt);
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
    double sum = 0.0;
    for (const auto &v : particles_.velocity)
        sum += 0.5 * config_.mass() * v.squaredNorm();
    return sum;
}
double Simulation::potential_energy() const {
    double sum = 0.0;
    for (const auto &p : particles_.position)
        sum -= config_.mass() * config_.gravity.dot(p - config_.tank.min);
    return sum;
}
} // namespace apple
