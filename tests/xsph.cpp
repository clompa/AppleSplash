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

/** Free block in the middle of the tank, no wall within the kernel support, so it has
 * a bulk interior, free-surface faces/edges and sparse corners. 2D: 12x12 particles,
 * R = 4 spacings. 3D: 6x6x6 particles, R = 2 spacings (the 3D default). With
 * parallel = true the block is larger than the OpenMP threshold. */
template <int D> Config<D> scene(bool parallel = false) {
    Config<D> c;
    c.spacing = c.boundary_spacing = D == 2 ? (parallel ? 0.01 : 0.025) : 0.05;
    c.support_radius = (D == 2 ? 4.0 : 2.0) * c.spacing;
    c.tank.min.setZero();
    c.tank.max.setOnes();
    const double half = D == 2 ? 0.15 : (parallel ? 0.225 : 0.15);
    c.block.min.setConstant(0.5 - half);
    c.block.max.setConstant(0.5 + half);
    c.validate();
    return c;
}

template <int D> struct Patch {
    Config<D> config;
    SceneBoundaries<D> walls;
    Particles<D> particles;
    SphOperators<D> operators;
    explicit Patch(const Config<D> &c, Positions<D> positions = {})
        : config(c), walls(config), operators(config, walls.samples()) {
        particles.position = positions.empty() ? sample_initial_fluid(config) : positions;
        particles.velocity.assign(particles.position.size(), Vec<D>::Zero());
        operators.rebuild(particles, walls.samples());
    }
};

template <int D> void randomize(Particles<D> &p, unsigned seed) {
    std::mt19937 generator(seed);
    std::uniform_real_distribution<double> uniform(-1.0, 1.0);
    for (auto &v : p.velocity)
        for (int a = 0; a < D; ++a)
            v[a] = uniform(generator);
}

template <int D> Vec<D> momentum(const Particles<D> &p) {
    Vec<D> sum = Vec<D>::Zero();
    for (const auto &v : p.velocity)
        sum += v;
    return sum;
}

/** Literal all-pairs formula, independent of the production neighbour lists:
 * v_i + eps * sum_j A W_ij / ((s_i + s_j)/2) * (v_j - v_i). */
template <int D>
Positions<D> reference_xsph(const Config<D> &c, const Particles<D> &p, double epsilon) {
    const CubicSpline<D> kernel(c.support_radius);
    Positions<D> result = p.velocity;
    for (std::size_t i = 0; i < p.position.size(); ++i)
        for (std::size_t j = 0; j < p.position.size(); ++j) {
            const double w = c.particle_volume() * kernel.value((p.position[i] - p.position[j]).norm()) /
                             (0.5 * (p.density_ratio[i] + p.density_ratio[j]));
            result[i] += epsilon * w * (p.velocity[j] - p.velocity[i]);
        }
    return result;
}

/** Largest weight sum max_i sum_{j != i} w_ij; the energy bound needs eps * this <= 1. */
template <int D> double max_weight_sum(const Config<D> &c, const Particles<D> &p) {
    const CubicSpline<D> kernel(c.support_radius);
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

template <int D> void zero_epsilon_is_noop() {
    Patch<D> patch(scene<D>());
    randomize(patch.particles, 1);
    const auto before = patch.particles.velocity;
    patch.operators.apply_xsph(patch.particles, 0.0);
    for (std::size_t i = 0; i < before.size(); ++i)
        check(patch.particles.velocity[i] == before[i], "epsilon = 0 must leave velocities bitwise unchanged");
}

template <int D> void uniform_flow_is_unchanged() {
    Patch<D> patch(scene<D>());
    Vec<D> uniform = Vec<D>::Zero();
    uniform[0] = 0.3;
    uniform[1] = -1.2;
    if constexpr (D == 3)
        uniform[2] = 0.7;
    patch.particles.velocity.assign(patch.particles.position.size(), uniform);
    patch.operators.apply_xsph(patch.particles, 0.1);
    for (const auto &v : patch.particles.velocity)
        check(v == uniform, "uniform velocity has no differences to smooth");
}

template <int D> void matches_reference_conserves_momentum_and_dissipates() {
    Patch<D> patch(scene<D>());
    const double weight_sum = max_weight_sum(patch.config, patch.particles);
    std::cout << D << "D max_i sum_j w_ij = " << weight_sum << '\n';
    check(weight_sum < 1.0, "test patch must satisfy the energy bound for every epsilon <= 1");

    for (double epsilon : {0.01, 0.1, 1.0}) {
        randomize(patch.particles, 2);
        const Particles<D> before = patch.particles;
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
        std::cout << D << "D epsilon=" << epsilon << " KE " << ke_before << " -> " << ke_after
                  << " momentum drift " << drift << '\n';
        check(ke_after < ke_before, "XSPH must remove kinetic energy from a non-uniform field");
    }
}

template <int D> void approaching_pair_slows_relative_motion() {
    // Two particles one spacing apart along x, moving toward each other at 1 m/s each.
    const Config<D> c = scene<D>();
    Vec<D> a = Vec<D>::Constant(0.5), b = a;
    b[0] += c.spacing;
    Patch<D> patch(c, {a, b});
    Vec<D> toward = Vec<D>::Zero();
    toward[0] = 1.0;
    patch.particles.velocity = {toward, Vec<D>(-toward)};
    const double epsilon = 0.1;
    patch.operators.apply_xsph(patch.particles, epsilon);

    const auto &s = patch.particles.density_ratio;
    const double w = c.particle_volume() * CubicSpline<D>(c.support_radius).value(c.spacing) /
                     (0.5 * (s[0] + s[1]));
    const double relative = patch.particles.velocity[0].x() - patch.particles.velocity[1].x();
    // Each particle moves eps*w*(2 m/s) toward the other, so relative speed 2 -> 2(1 - 2 eps w).
    check(std::abs(relative - 2.0 * (1.0 - 2.0 * epsilon * w)) < 1e-14, "pair relative speed");
    check(relative > 0.0 && relative < 2.0, "pair slows down without reversing");
    check(std::abs(patch.particles.velocity[0].x() + patch.particles.velocity[1].x()) < 1e-15,
          "pair centre-of-mass velocity stays zero");
    for (int axis = 1; axis < D; ++axis)
        check(patch.particles.velocity[0][axis] == 0.0 && patch.particles.velocity[1][axis] == 0.0,
              "no sideways velocity appears");
}

template <int D> void parallel_matches_serial_above_cutoff() {
    const Config<D> c = scene<D>(true);
    Patch<D> patch(c);
    check(patch.particles.velocity.size() > parallel_particle_threshold,
          "fixture must exercise the OpenMP path");
    randomize(patch.particles, 42);
    const Particles<D> before = patch.particles;
    const double epsilon = 0.1;
    const auto expected = reference_xsph(c, before, epsilon);
    Particles<D> serial = before, parallel = before, disabled = before;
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
    Config<2> c = scene<2>();
    c.xsph_epsilon = 0.05;
    check(Config<2>::parse(c.json()).xsph_epsilon == 0.05, "xsph_epsilon round trips through JSON");

    auto j = c.json();
    j["fluid"].erase("xsph_epsilon");
    check(Config<2>::parse(j).xsph_epsilon == 0.0, "missing xsph_epsilon means XSPH off");

    for (double bad : {-0.1, 1.5, std::nan("")}) {
        Config<2> invalid = scene<2>();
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

template <int D> void simulation_uses_epsilon() {
    // A shear flow in a full step: XSPH off must equal a default config bitwise,
    // XSPH on must change the result.
    Config<D> c = scene<D>();
    c.duration = c.initial_dt = c.max_dt = 0.001;
    auto run = [&](double epsilon, bool set) {
        Config<D> run_config = c;
        if (set)
            run_config.xsph_epsilon = epsilon;
        Simulation<D> sim(run_config);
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
    zero_epsilon_is_noop<2>();
    zero_epsilon_is_noop<3>();
    uniform_flow_is_unchanged<2>();
    uniform_flow_is_unchanged<3>();
    matches_reference_conserves_momentum_and_dissipates<2>();
    matches_reference_conserves_momentum_and_dissipates<3>();
    approaching_pair_slows_relative_motion<2>();
    approaching_pair_slows_relative_motion<3>();
    parallel_matches_serial_above_cutoff<2>();
    parallel_matches_serial_above_cutoff<3>();
    config_range_and_round_trip();
    simulation_uses_epsilon<2>();
    simulation_uses_epsilon<3>();
    std::cout << "XSPH tests passed\n";
}
