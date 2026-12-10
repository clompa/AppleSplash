#include "boundaries.h"
#include "config.h"
#include "parallel.h"
#include "scene_initialization.h"
#include "simulation.h"
#include "sph_operators.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}

/** Free 12x12 block in the middle of the tank: no wall within the kernel support,
 * so it has a bulk interior, free-surface edges and sparse corners. */
Config<2> scene() {
    Config<2> c;
    c.spacing = c.boundary_spacing = 0.025;
    c.support_radius = 0.1;
    c.tank = {{0, 0}, {1, 1}};
    c.block = {{0.35, 0.35}, {0.65, 0.65}};
    c.validate();
    return c;
}

struct Patch {
    Config<2> config;
    SceneBoundaries<2> walls;
    Particles<2> particles;
    SphOperators<2> operators;
    explicit Patch(const Config<2> &c, Positions2 positions = {})
        : config(c), walls(config), operators(config, walls.samples()) {
        particles.position = positions.empty() ? sample_initial_fluid(config) : positions;
        particles.velocity.assign(particles.position.size(), Vec2::Zero());
        operators.rebuild(particles, walls.samples());
    }
};

void randomize(Particles<2> &p, unsigned seed) {
    std::mt19937 generator(seed);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    for (auto &v : p.velocity)
        v = {uniform(generator), uniform(generator)};
}

Vec2 momentum(const Particles<2> &p) {
    Vec2 sum = Vec2::Zero();
    for (const auto &v : p.velocity)
        sum += v;
    return sum;
}

/** Literal all-pairs formula, independent of the production neighbour lists:
 * v_i + eps * sum_j A W_ij / ((s_i + s_j)/2) * (v_j - v_i). */
Positions2 reference_xsph(const Config<2> &c, const Particles<2> &p, double epsilon) {
    const CubicSpline2D kernel(c.support_radius);
    Positions2 result = p.velocity;
    for (std::size_t i = 0; i < p.position.size(); ++i)
        for (std::size_t j = 0; j < p.position.size(); ++j) {
            const double w = c.particle_volume() * kernel.value((p.position[i] - p.position[j]).norm()) /
                             (0.5 * (p.density_ratio[i] + p.density_ratio[j]));
            result[i] += epsilon * w * (p.velocity[j] - p.velocity[i]);
        }
    return result;
}

/** Largest weight sum max_i sum_{j != i} w_ij; the energy bound needs eps * this <= 1. */
double max_weight_sum(const Config<2> &c, const Particles<2> &p) {
    const CubicSpline2D kernel(c.support_radius);
    double maximum = 0.0;
    for (std::size_t i = 0; i < p.position.size(); ++i) {
        double sum = 0.0;
        for (std::size_t j = 0; j < p.position.size(); ++j)
            if (i != j)
                sum += c.particle_volume() * kernel.value((p.position[i] - p.position[j]).norm()) /
                       (0.5 * (p.density_ratio[i] + p.density_ratio[j]));
        maximum = std::max(maximum, sum);
    }
    return maximum;
}

void zero_epsilon_is_noop() {
    Patch patch(scene());
    randomize(patch.particles, 1);
    const auto before = patch.particles.velocity;
    patch.operators.apply_xsph(patch.particles, 0.0);
    for (std::size_t i = 0; i < before.size(); ++i)
        check(patch.particles.velocity[i] == before[i], "epsilon = 0 must leave velocities bitwise unchanged");
}

void uniform_flow_is_unchanged() {
    Patch patch(scene());
    patch.particles.velocity.assign(patch.particles.position.size(), Vec2(0.3, -1.2));
    patch.operators.apply_xsph(patch.particles, 0.1);
    for (const auto &v : patch.particles.velocity)
        check(v == Vec2(0.3, -1.2), "uniform velocity has no differences to smooth");
}

void matches_reference_conserves_momentum_and_dissipates() {
    Patch patch(scene());
    const double weight_sum = max_weight_sum(patch.config, patch.particles);
    std::cout << "max_i sum_j w_ij = " << weight_sum << '\n';
    check(weight_sum < 1.0, "test patch must satisfy the energy bound for every epsilon <= 1");

    for (double epsilon : {0.01, 0.1, 1.0}) {
        randomize(patch.particles, 2);
        const Particles<2> before = patch.particles;
        const auto expected = reference_xsph(patch.config, before, epsilon);
        patch.operators.apply_xsph(patch.particles, epsilon);

        double error = 0.0;
        for (std::size_t i = 0; i < expected.size(); ++i)
            error = std::max(error, (patch.particles.velocity[i] - expected[i]).norm());
        check(error < 1e-13, "operator must match the literal all-pairs formula");

        // Every pair change is equal and opposite, so the sum is unchanged up to round-off.
        const double drift = (momentum(patch.particles) - momentum(before)).norm();
        check(drift < 1e-12, "XSPH must conserve total fluid momentum");

        const double ke_before = kinetic_energy(before, 1.0);
        const double ke_after = kinetic_energy(patch.particles, 1.0);
        std::cout << "epsilon=" << epsilon << " KE " << ke_before << " -> " << ke_after
                  << " momentum drift " << drift << '\n';
        check(ke_after < ke_before, "XSPH must remove kinetic energy from a non-uniform field");
    }
}

void approaching_pair_slows_relative_motion() {
    // Two particles one spacing apart, moving toward each other at 1 m/s each.
    const Config<2> c = scene();
    Patch patch(c, {{0.5, 0.5}, {0.5 + c.spacing, 0.5}});
    patch.particles.velocity = {{1.0, 0.0}, {-1.0, 0.0}};
    const double epsilon = 0.1;
    patch.operators.apply_xsph(patch.particles, epsilon);

    const auto &s = patch.particles.density_ratio;
    const double w = c.particle_volume() * CubicSpline2D(c.support_radius).value(c.spacing) / (0.5 * (s[0] + s[1]));
    const double relative = patch.particles.velocity[0].x() - patch.particles.velocity[1].x();
    // Each particle moves eps*w*(2 m/s) toward the other, so relative speed 2 -> 2(1 - 2 eps w).
    check(std::abs(relative - 2.0 * (1.0 - 2.0 * epsilon * w)) < 1e-14, "pair relative speed");
    check(relative > 0.0 && relative < 2.0, "pair slows down without reversing");
    check(std::abs(patch.particles.velocity[0].x() + patch.particles.velocity[1].x()) < 1e-15,
          "pair centre-of-mass velocity stays zero");
    check(patch.particles.velocity[0].y() == 0.0 && patch.particles.velocity[1].y() == 0.0,
          "no sideways velocity appears");
}

void parallel_matches_serial_above_cutoff() {
    Config<2> c = scene();
    c.spacing = c.boundary_spacing = 0.01;
    c.support_radius = 0.04;
    c.validate();
    Patch patch(c);
    check(patch.particles.velocity.size() > parallel_particle_threshold,
          "fixture must exercise the OpenMP path");
    randomize(patch.particles, 42);
    const Particles<2> before = patch.particles;
    const double epsilon = 0.1;
    const auto expected = reference_xsph(c, before, epsilon);
    Particles<2> serial = before, parallel = before, disabled = before;
#ifdef _OPENMP
    const int previous_threads = omp_get_max_threads();
    const int previous_dynamic = omp_get_dynamic();
    omp_set_dynamic(0);
    omp_set_num_threads(1);
#endif
    patch.operators.apply_xsph(serial, epsilon);
#ifdef _OPENMP
    omp_set_num_threads(4);
#endif
    patch.operators.apply_xsph(parallel, epsilon);
    patch.operators.apply_xsph(disabled, 0.0);
    check(serial.velocity == parallel.velocity, "enabled XSPH differs between serial and four threads");
    check(disabled.velocity == before.velocity, "large disabled XSPH fixture must be unchanged");
    double error = 0.0;
    for (std::size_t i = 0; i < expected.size(); ++i)
        error = std::max(error, (parallel.velocity[i]-expected[i]).norm());
    check(error < 1e-13, "parallel XSPH differs from independent all-pairs formula");
    check((momentum(parallel)-momentum(before)).norm() < 1e-11,
          "parallel XSPH changes momentum beyond rounding");
    check(kinetic_energy(parallel, 1.0) < kinetic_energy(before, 1.0),
          "parallel fixture must dissipate nonuniform velocity");
#ifdef _OPENMP
    omp_set_num_threads(previous_threads);
    omp_set_dynamic(previous_dynamic);
#endif
}

void config_range_and_round_trip() {
    Config<2> c = scene();
    c.xsph_epsilon = 0.05;
    check(Config<2>::parse(c.json()).xsph_epsilon == 0.05, "xsph_epsilon round trips through JSON");

    auto j = c.json();
    j["fluid"].erase("xsph_epsilon");
    check(Config<2>::parse(j).xsph_epsilon == 0.0, "missing xsph_epsilon means XSPH off");

    for (double bad : {-0.1, 1.5, std::nan("")}) {
        Config<2> invalid = scene();
        invalid.xsph_epsilon = bad;
        bool rejected = false;
        try {
            invalid.validate();
        } catch (const std::exception &) {
            rejected = true;
        }
        check(rejected, "xsph_epsilon outside [0, 1] must be rejected");
    }
}

void simulation_uses_epsilon() {
    // A shear flow in a full step: XSPH off must equal a default config bitwise,
    // XSPH on must change the result.
    Config<2> c = scene();
    c.duration = c.initial_dt = c.max_dt = 0.001;
    auto run = [&](double epsilon, bool set) {
        Config<2> run_config = c;
        if (set)
            run_config.xsph_epsilon = epsilon;
        Simulation<2> sim(run_config);
        // Shear: velocity varies with height, so XSPH has something to smooth.
        for (std::size_t i = 0; i < sim.particles().velocity.size(); ++i)
            sim.particles().velocity[i].x() = 2.0 * (sim.particles().position[i].y() - 0.5);
        sim.step();
        return sim.particles().velocity;
    };
    const auto defaulted = run(0.0, false), off = run(0.0, true), on = run(0.1, true);
    check(defaulted == off, "explicit epsilon = 0 reproduces the default bitwise");
    check(on != off, "nonzero epsilon must change the simulated velocities");
}
} // namespace

int main() {
    zero_epsilon_is_noop();
    uniform_flow_is_unchanged();
    matches_reference_conserves_momentum_and_dissipates();
    approaching_pair_slows_relative_motion();
    parallel_matches_serial_above_cutoff();
    config_range_and_round_trip();
    simulation_uses_epsilon();
    std::cout << "XSPH tests passed\n";
}
