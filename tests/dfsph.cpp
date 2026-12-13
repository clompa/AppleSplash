#include "simulation.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
void near(double actual, double expected, double tolerance, const char *message) {
    if (std::abs(actual - expected) > tolerance * std::max(1.0, std::abs(expected)))
        std::cerr << message << ": actual=" << actual << " expected=" << expected << '\n';
    check(std::abs(actual - expected) <= tolerance * std::max(1.0, std::abs(expected)), message);
}
Config<2> scene() {
    Config<2> c;
    c.spacing = 0.025;
    c.boundary_spacing = 0.025;
    c.support_radius = 0.1;
    c.block = {{0.4, 0.4}, {0.7, 0.7}};
    c.gravity.setZero();
    c.warm_start = false;
    c.relaxation = 1.0;
    c.max_iterations = c.min_density_iterations = c.min_divergence_iterations = 1;
    return c;
}

/** Independent literal Eq. 6/8 and Algorithms 2/3 using per-depth masses.
 * No production density/rate/factor/correction helper constructs the expectation.
 */
Positions2 paper_iteration(const Config<2> &c, const Particles<2> &p, double dt, bool density,
                          std::vector<double> *stiffness = nullptr,
                          const BoundarySamples<2> *boundary = nullptr) {
    const std::size_t n = p.position.size();
    CubicSpline2D kernel(c.support_radius);
    const double mass = c.mass() / c.slice_depth;
    std::vector<double> rho(n), rate(n), kappa(n);
    for (std::size_t i = 0; i < n; ++i) {
        Vec2 gradient_sum = Vec2::Zero();
        double gradient_squared = 0.0;
        for (std::size_t j = 0; j < n; ++j) {
            const Vec2 gradient = mass * kernel.gradient(p.position[i] - p.position[j]);
            rho[i] += mass * kernel.value((p.position[i] - p.position[j]).norm());
            rate[i] += (p.velocity[i] - p.velocity[j]).dot(gradient);
            gradient_sum += gradient;
            gradient_squared += gradient.squaredNorm();
        }
        // Static Akinci samples contribute Psi'=rho0*V_b in the per-depth mass
        // convention. They enter the gradient sum, not the neighbor-square term:
        // their velocities are prescribed zero during this fluid projection.
        if (boundary)
            for (std::size_t b = 0; b < boundary->position.size(); ++b) {
                const Vec2 offset = p.position[i] - boundary->position[b];
                const double psi = c.rest_density * boundary->volume[b];
                const Vec2 gradient = psi * kernel.gradient(offset);
                rho[i] += psi * kernel.value(offset.norm());
                rate[i] += p.velocity[i].dot(gradient);
                gradient_sum += gradient;
            }
        const double alpha = rho[i] / std::max(gradient_sum.squaredNorm() + gradient_squared, 1e-6);
        kappa[i] = density
                       ? std::max(rho[i] + dt * rate[i] - c.rest_density, 0.0) * alpha / (dt * dt)
                       : std::max(rate[i], 0.0) * alpha / dt;
    }
    if (stiffness)
        *stiffness = kappa;
    Positions2 expected = p.velocity;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            expected[i] -= dt * mass * (kappa[i] / rho[i] + kappa[j] / rho[j]) *
                           kernel.gradient(p.position[i] - p.position[j]);
    // Akinci Eq. 9 with the DFSPH correspondence delta_p=rho_i*kappa_i.
    // Only the fluid coefficient appears: there is no boundary pressure unknown.
    if (boundary)
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t b = 0; b < boundary->position.size(); ++b)
                expected[i] -= dt * c.rest_density * boundary->volume[b] * kappa[i] / rho[i] *
                               kernel.gradient(p.position[i] - boundary->position[b]);
    return expected;
}
void literal_paper_test() {
    for (bool density : {false, true}) {
        for (double dt : {0.001, 0.0005}) {
            auto c = scene();
            c.slice_depth = 0.7; // Mass convention must not accidentally depend on slice depth.
            Simulation<2> sim(c);
            for (auto &x : sim.particles().position)
                x = Vec2(0.55, 0.55) + 0.98 * (x - Vec2(0.55, 0.55));
            for (std::size_t i = 0; i < sim.particles().velocity.size(); ++i)
                sim.particles().velocity[i] =
                    -2.0 * (sim.particles().position[i] - Vec2(0.55, 0.55));
            sim.refresh_geometry();
            const auto expected = paper_iteration(c, sim.particles(), dt, density);
            const auto stats = density ? sim.project_density(dt) : sim.project_divergence(dt);
            check(stats.initial_mean > 0.0 && stats.iterations == 1,
                  "nontrivial single paper iteration");
            for (std::size_t i = 0; i < expected.size(); ++i)
                near((sim.particles().velocity[i] - expected[i]).norm(), 0.0, 2e-11,
                     "normalized solver matches literal mass-form paper update");
        }
    }
}

TankBoundaries<2> distant_contact_segments(Config<2> c, std::size_t count) {
    // The solver currently requires a tank-contact object. Put its finite segments
    // far outside the fixture, while the SPH geometry retains the REAL nearby
    // Akinci walls. This isolates pressure without adding a test-only solver mode.
    c.tank.min += Vec2(10, 10);
    c.tank.max += Vec2(10, 10);
    c.block.min += Vec2(10, 10);
    c.block.max += Vec2(10, 10);
    TankBoundaries<2> contact(c);
    contact.reset_contacts(count);
    return contact;
}

void static_boundary_paper_test() {
    double max_velocity_error = 0.0;
    int comparisons = 0;
    for (bool corner : {false, true}) {
        for (double spacing : {0.025, 0.0125, 0.02}) {
            for (double depth : {0.7, 2.3}) {
                auto c = scene();
                c.tank = {{0, 0}, {1, 1}};
                c.block = corner ? Box2{{0, 0}, {0.15, 0.15}} :
                                   Box2{{0.4, 0}, {0.55, 0.15}};
                c.boundary_spacing = spacing;
                // Deliberately over-supported fixture so BOTH cold projections
                // have a nonzero correction. This is not a production placement.
                c.boundary_offset_ratio = 0.5;
                c.slice_depth = depth;
                Simulation<2> initial(c);
                auto original = initial.particles();
                const auto boundary = initial.boundaries();
                for (std::size_t i = 0; i < original.velocity.size(); ++i)
                    original.velocity[i] = {corner ? -0.07 : 0.01, -0.1};

                for (bool density : {false, true}) {
                    for (double dt : {0.001, 0.0005}) {
                        auto p = original;
                        SphOperators<2> geometry(c, boundary);
                        geometry.rebuild(p, boundary);
                        const auto expected = paper_iteration(c, p, dt, density, nullptr, &boundary);
                        const auto fluid_only = paper_iteration(c, p, dt, density);
                        auto contact = distant_contact_segments(c, p.position.size());
                        StepStats<2> step;
                        DfsphSolver<2> solver({1e-12, 1e-12, 1.0, 1, 1, 1, false});

                        // One cold, full update is compared with literal per-depth
                        // masses and Psi, at two dt powers and nonunit slice depths.
                        const auto stats = density
                            ? solver.solve_density(p, geometry, contact, dt, c.mass(), step)
                            : solver.solve_divergence(p, geometry, contact, dt, c.mass(), step);
                        check(stats.initial_mean > 0 && stats.iterations == 1,
                              "static wall reference exercises a nonzero cold iteration");
                        check(step.wall_contacts == 0 && step.contact_kinetic_change == 0,
                              "geometric contact did not intervene in pressure reference");
                        double boundary_effect = 0.0;
                        for (std::size_t i = 0; i < expected.size(); ++i) {
                            const double error = (p.velocity[i]-expected[i]).norm();
                            max_velocity_error = std::max(max_velocity_error, error);
                            near(error, 0.0, 2e-11,
                                 "static Akinci update matches literal paper coefficients");
                            boundary_effect += (expected[i]-fluid_only[i]).squaredNorm();
                            near((p.position[i]-original.position[i]).norm(), 0.0, 0.0,
                                 "projection holds positions fixed");
                        }
                        check(boundary_effect > 1e-8, "fixture actually depends on boundary pressure");
                        ++comparisons;
                    }
                }
            }
        }
    }
    std::cout << "Static Akinci paper comparisons=" << comparisons
              << " max velocity error=" << max_velocity_error << " m/s; no contact applied\n";
}

void static_boundary_floor_test() {
    auto c = scene();
    const CubicSpline2D kernel(c.support_radius);
    BoundarySamples<2> boundary;
    boundary.position = {{0.5 + c.support_radius - 1e-6, 0.5}};
    boundary.local_position = boundary.position;
    boundary.velocity = {Vec2::Zero()};
    boundary.body_id = {0};
    boundary.volume = {1/kernel.value(0)}; // Akinci self sum for one boundary sample.
    Particles<2> p;
    p.position = {{0.5, 0.5}};
    p.velocity = {{1, 0}};
    SphOperators<2> geometry(c, boundary);
    geometry.rebuild(p, boundary);

    // With no fluid neighbor, D contains only |V_b grad W|². A near-cutoff
    // interaction exercises the converted mass-denominator floor for a wall term.
    const Vec2 q = boundary.volume[0] * kernel.gradient(p.position[0]-boundary.position[0]);
    check(q.squaredNorm() > 0 && q.squaredNorm() < 1e-6/(c.rest_density*c.rest_density),
          "weak boundary interaction exercises the floor");
    near(geometry.inverse_diagonal()[0], c.rest_density*c.rest_density/1e-6, 1e-13,
         "static wall uses the converted denominator floor");
    const auto expected = paper_iteration(c, p, 0.001, false, nullptr, &boundary);
    auto contact = distant_contact_segments(c, 1);
    StepStats<2> step;
    DfsphSolver<2> solver({1e-30, 1e-30, 1.0, 1, 1, 1, false});
    solver.solve_divergence(p, geometry, contact, 0.001, c.mass(), step);
    near((p.velocity[0]-expected[0]).norm(), 0.0, 1e-13, "clamped static wall correction");
    check(step.wall_contacts == 0, "no contact in weak-wall floor check");
}

void sparse_and_singular_test() {
    const auto c = scene();
    BoundarySamples<2> empty;
    SphOperators<2> geometry(c, empty);
    Particles<2> p;
    p.position = {{0.5, 0.5}, {0.5 + c.support_radius - 1e-6, 0.5}};
    p.velocity = {{1, 0}, {-1, 0}};
    geometry.rebuild(p, empty);
    const Vec2 g =
        c.particle_volume() * CubicSpline2D(c.support_radius).gradient(p.position[0] - p.position[1]);
    const double D = 2 * g.squaredNorm();
    check(D > 0 && D < 1e-6 / (c.rest_density * c.rest_density),
          "weak pair exercises denominator floor");
    near(geometry.inverse_diagonal()[0], c.rest_density * c.rest_density / 1e-6, 1e-13,
         "normalized floor equals mass-form floor");
    TankBoundaries<2> walls(c);
    walls.reset_contacts(2);
    StepStats<2> step;
    DfsphSolver<2> solver({1e-30, 1e-30, 1, 1, 1, 1, false});
    const auto expected = paper_iteration(c, p, 0.001, false);
    const double before = p.velocity[0].x();
    const auto stats = solver.solve_divergence(p, geometry, walls, 0.001, c.mass(), step);
    check(stats.eligible == 2 && p.velocity[0].x() < before,
          "sparse particles receive finite corrections");
    near((p.velocity[0] - expected[0]).norm(), 0, 1e-14,
         "sparse update matches clamped paper denominator");

    // An isolated particle has a finite factor but zero response. An impossible
    // density constraint must fail honestly instead of being excluded from the mean.
    p.position.resize(1);
    p.velocity = {{0, 0}};
    geometry.rebuild(p, empty);
    walls.reset_contacts(1);
    check(std::isfinite(geometry.inverse_diagonal()[0]), "zero-gradient inverse remains finite");
    p.density_ratio[0] = 1.1;
    const auto singular = solver.solve_density(p, geometry, walls, 0.001, c.mass(), step);
    check(!singular.converged && singular.eligible == 1, "unresponsive residual remains counted");
    near(p.velocity[0].norm(), 0, 0, "zero gradient cannot produce velocity correction");
}

void warm_start_test() {
    for (bool density : {false, true}) {
        auto c = scene();
        c.warm_start = true;
        Simulation<2> sim(c);
        for (auto &x : sim.particles().position)
            x = Vec2(.55, .55) + .98 * (x - Vec2(.55, .55));
        sim.refresh_geometry();
        const auto original = sim.particles();
        const double dt = .001;
        if (density)
            sim.project_density(dt);
        else {
            for (std::size_t i = 0; i < original.position.size(); ++i)
                sim.particles().velocity[i] = -2 * (original.position[i] - Vec2(.55, .55));
            sim.project_divergence(dt);
        }
        // A new externally imposed velocity can remove all pressure demand. Even
        // with a live history, the next solve must release it, not accelerate flow.
        for (std::size_t i = 0; i < original.position.size(); ++i)
            sim.particles().velocity[i] = 100 * (original.position[i] - Vec2(.55, .55));
        const auto expansion = sim.particles().velocity;
        const auto released =
            density ? sim.project_density(dt / 2) : sim.project_divergence(dt / 2);
        check(released.converged, "warm-start release reaches compression tolerance");
        for (std::size_t i = 0; i < expansion.size(); ++i)
            near((sim.particles().velocity[i] - expansion[i]).norm(), 0, 1e-10,
                 "stale pressure releases during expansion with changed dt");

        // Explicit refresh invalidates history for arbitrary test edits.
        sim.refresh_geometry();
        for (auto &v : sim.particles().velocity)
            v.setZero();
        const auto cold_expected = paper_iteration(c, sim.particles(), dt, false);
        sim.project_divergence(dt);
        for (std::size_t i = 0; i < cold_expected.size(); ++i)
            near((sim.particles().velocity[i] - cold_expected[i]).norm(), 0, 1e-12,
                 "refresh resets histories");
    }
}

/** A solved constraint can still carry pressure. Exercise full reuse followed
 * by release, in both dimensions, without any mandatory iteration hiding it.
 */
template <int D> void zero_compression_warm_test() {
    Config<D> c;
    c.tank = {Vec<D>::Zero(), Vec<D>::Ones()};
    c.block = {Vec<D>::Constant(.4), Vec<D>::Constant(.6)};
    c.spacing = c.boundary_spacing = .025;
    c.support_radius = .1;
    BoundarySamples<D> empty;
    Particles<D> p;
    p.position = {Vec<D>::Constant(.5), Vec<D>::Constant(.5)};
    p.position[1].x() += .05;
    p.velocity = {Vec<D>::Zero(), Vec<D>::Zero()};
    p.velocity[0].x() = 1;
    p.velocity[1].x() = -1;
    SphOperators<D> geometry(c, empty);
    geometry.rebuild(p, empty);
    TankBoundaries<D> walls(c);
    walls.reset_contacts(2);
    StepStats<D> step;
    DfsphSolver<D> solver({1e-12, 1e-12, .25, 0, 0, 200, true});

    // First create a nonzero pressure history from an approaching pair.
    const auto first = solver.solve_divergence(p, geometry, walls, .001, c.mass(), step);
    check(first.converged && first.iterations > 0, "pair creates converged pressure history");
    for (auto &velocity : p.velocity)
        velocity.setZero();

    // The new velocities need no pressure. Full reuse initially causes expansion,
    // so the active-pressure residual must request iterations to release it.
    // With the old zero-compression cap, this solve incorrectly skips reuse.
    const auto released = solver.solve_divergence(p, geometry, walls, .0005, c.mass(), step);
    near(released.initial_mean, 0, 0, "new pair starts with zero compression");
    check(released.iterations > 0, "zero compression does not discard pressure history");
    check(released.converged, "unneeded warm pressure is released");
    for (const auto &velocity : p.velocity)
        near(velocity.norm(), 0, 1e-8, "pressure release restores stationary pair");
}

// Verify the adaptive warm guess itself, before any new Jacobi increment can
// conceal an incorrect timestep power. Expected values use literal mass terms.
void warm_timestep_and_separation_test() {
    for (bool density : {false, true}) {
        auto c = scene();
        c.warm_start = true;
        Simulation<2> sim(c);
        for (auto &x : sim.particles().position)
            x = Vec2(.55, .55) + .98 * (x - Vec2(.55, .55));
        for (std::size_t i = 0; i < sim.particles().position.size(); ++i)
            sim.particles().velocity[i] = -2 * (sim.particles().position[i] - Vec2(.55, .55));
        sim.refresh_geometry();
        const double old_dt = .001, new_dt = .0005;
        std::vector<double> kappa;
        paper_iteration(c, sim.particles(), old_dt, density, &kappa);
        if (density)
            sim.project_density(old_dt);
        else
            sim.project_divergence(old_dt);

        // The other solve has no history yet. Its first full iteration must still
        // equal the cold paper update, regardless of the populated history above.
        const auto other_expected = paper_iteration(c, sim.particles(), old_dt, !density);
        if (density)
            sim.project_divergence(old_dt);
        else
            sim.project_density(old_dt);
        for (std::size_t i = 0; i < other_expected.size(); ++i)
            near((sim.particles().velocity[i] - other_expected[i]).norm(), 0, 2e-10,
                 "density and divergence histories remain independent");

        for (std::size_t i = 0; i < sim.particles().position.size(); ++i)
            sim.particles().velocity[i] = -100 * (sim.particles().position[i] - Vec2(.55, .55));
        const auto before = sim.particles();
        const std::size_t n = before.position.size();
        CubicSpline2D kernel(c.support_radius);
        const double mass = c.mass() / c.slice_depth;
        std::vector<double> rho(n);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j)
                rho[i] += mass * kernel.value((before.position[i] - before.position[j]).norm());
            // Reuse the complete summed stiffness, with only the timestep-power
            // conversion. Current compression must not cap the pressure guess.
            kappa[i] *= density ? (old_dt * old_dt) / (new_dt * new_dt) : old_dt / new_dt;
        }
        auto warm_velocity = before.velocity;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                warm_velocity[i] -= new_dt * mass * (kappa[i] / rho[i] + kappa[j] / rho[j]) *
                                    kernel.gradient(before.position[i] - before.position[j]);
        double expected_mean = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double rate = 0;
            for (std::size_t j = 0; j < n; ++j)
                rate += mass * (warm_velocity[i] - warm_velocity[j])
                                   .dot(kernel.gradient(before.position[i] - before.position[j]));
            expected_mean += std::max(new_dt * rate / c.rest_density +
                                          (density ? rho[i] / c.rest_density - 1 : 0),
                                      0.0) /
                             n;
        }
        check(expected_mean > 0, "warm timestep check has a measurable residual");
        const auto stats = density ? sim.project_density(new_dt) : sim.project_divergence(new_dt);
        near(stats.after_warm_mean, expected_mean, 1e-12,
             "warm-start timestep powers match mass-form guess");
    }
}

// An almost empty support can store a large stiffness. When the pair gains
// support, signed increments must release excess warm pressure without adding
// kinetic energy, even though the reused guess is no longer capped.
void changing_support_warm_test() {
    auto c = scene();
    BoundarySamples<2> empty;
    Particles<2> p;
    p.position = {{.5, .5}, {.5 + c.support_radius - 1e-6, .5}};
    p.velocity = {{1, 0}, {-1, 0}};
    SphOperators<2> geometry(c, empty);
    geometry.rebuild(p, empty);
    TankBoundaries<2> walls(c);
    walls.reset_contacts(2);
    DfsphSolver<2> solver({1e-8, 1e-8, .25, 2, 1, 200, true});
    StepStats<2> step;
    solver.solve_divergence(p, geometry, walls, .001, c.mass(), step);
    p.position[1] = {.55, .5};
    p.velocity = {{1, 0}, {-1, 0}};
    geometry.rebuild(p, empty); // Actual stepping preserves history while geometry changes.
    const double before = kinetic_energy(p, c.mass());
    const auto result = solver.solve_divergence(p, geometry, walls, .0005, c.mass(), step);
    check(result.converged, "support-change warm solve converges");
    check(kinetic_energy(p, c.mass()) <= before + 1e-8,
          "transported warm stiffness cannot inject pair energy");
}

/** Constraint strength uses the full Jacobian row, including boundaries, and
 * stays dimensionless when lengths, sampling and kernel radius scale together.
 */
template <int D> void constraint_response_test() {
    Config<D> c;
    c.spacing = .025;
    c.support_radius = .1;
    BoundarySamples<D> empty;
    Particles<D> p;
    const Vec<D> center = Vec<D>::Constant(.5);
    p.position = {center, center - .025 * Vec<D>::Unit(0), center + .025 * Vec<D>::Unit(0)};
    p.velocity.assign(3, Vec<D>::Zero());
    SphOperators<D> geometry(c, empty);
    geometry.rebuild(p, empty);

    // At the center the two gradient vectors cancel, but the sum of their
    // squared magnitudes is positive: symmetric interior fluid is supported.
    CubicSpline<D> kernel(c.support_radius);
    const Vec<D> g = c.particle_volume() * kernel.gradient(p.position[0] - p.position[1]);
    const double expected = c.support_radius * c.support_radius * 2 * g.squaredNorm();
    check(expected > 0, "symmetric fixture has a pressure response");
    near(geometry.constraint_response()[0], expected, 1e-12, "squared gradients prevent cancellation");

    // Uniform rescaling changes the dimensional diagonal, not R² times it.
    auto scaled = c;
    scaled.spacing *= 2;
    scaled.support_radius *= 2;
    for (auto &position : p.position) position *= 2;
    SphOperators<D> scaled_geometry(scaled, empty);
    scaled_geometry.rebuild(p, empty);
    near(scaled_geometry.constraint_response()[0], expected, 1e-12, "response is scale invariant");

    // A truly isolated particle has zero response even though its inverse
    // diagonal is finite because of the numerical floor. Boundary support alone
    // can then make this same particle eligible to retain pressure history.
    p.position = {center};
    p.velocity = {Vec<D>::Zero()};
    geometry.rebuild(p, empty);
    near(geometry.constraint_response()[0], 0, 0, "response is measured before the floor");
    BoundarySamples<D> boundary;
    boundary.position = {center - .025 * Vec<D>::Unit(0)};
    boundary.velocity = {Vec<D>::Zero()};
    boundary.volume = {c.particle_volume()};
    geometry.rebuild(p, boundary);
    const double wall_response = c.support_radius * c.support_radius * g.squaredNorm();
    near(geometry.constraint_response()[0], wall_response, 1e-12, "Akinci gradients support the constraint");
    check(wall_response > c.warm_start_min_response, "wall-only fixture retains meaningful support");
}

/** Include many unaffected particles so global averaging cannot hide a stale
 * pair guess from this regression, as it did in the dam-break failure.
 */
template <int D> void history_loss_test(bool isolate, bool density) {
    Config<D> c;
    c.tank = {Vec<D>::Zero(), Vec<D>::Ones()};
    c.spacing = c.boundary_spacing = .07;
    c.support_radius = .1;
    Particles<D> p;
    p.position = {Vec<D>::Constant(.5), Vec<D>::Constant(.5)};
    p.position[1].x() += .05;

    // Independent stationary particles above the open tank add no pair forces.
    // The active pair is slightly compressed, giving both projections a real
    // pressure history without overriding any density or gradient calculation.
    for (int i = 0; i < 1024; ++i) {
        Vec<D> background = Vec<D>::Constant(.5);
        background.x() = 10 + .3 * i;
        background.y() = 2;
        p.position.push_back(background);
    }
    p.velocity.assign(p.position.size(), Vec<D>::Zero());
    BoundarySamples<D> empty;
    SphOperators<D> geometry(c, empty);
    geometry.rebuild(p, empty);
    TankBoundaries<D> walls(c);
    walls.reset_contacts(p.position.size());
    StepStats<D> step;
    DfsphSolver<D> solver({1e-4, 1e-3, .5, 2, 1, 200, true, c.warm_start_min_response});

    // Populate the two independent histories. Re-impose approach for divergence;
    // density projection may already have removed that relative motion.
    solver.solve_density(p, geometry, walls, .001, c.mass(), step);
    p.velocity[0].x() = 1;
    p.velocity[1].x() = -1;
    solver.solve_divergence(p, geometry, walls, .001, c.mass(), step);

    // Lose effective support. Test the rebuild notification in the isolated
    // variant, and the standalone projection's entry check in the weak variant.
    p.position[1].x() = .5 + (isolate ? .2 : c.support_radius - 1e-6);
    geometry.rebuild(p, empty);
    check(geometry.constraint_response()[0] < c.warm_start_min_response, "pair loses support");
    if (isolate) {
        // No projection runs before reconnection: memory must already be gone.
        check(solver.invalidate_unsupported_history(geometry) == 4, "both pair histories are cleared");
        check(solver.invalidate_unsupported_history(geometry) == 0, "resets count nonzero entries only");
    } else {
        // Standalone callers may rebuild geometry themselves. Projection entry
        // clears their history too; fresh weak corrections remain enabled, but
        // their potentially large coefficients must not become future guesses.
        p.velocity[0].x() = 1;
        p.velocity[1].x() = -1;
        const auto weak = solver.solve_divergence(p, geometry, walls, .001, c.mass(), step);
        check(step.warm_start_history_resets == 4, "standalone solve clears both histories");
        check(weak.eligible == static_cast<int>(p.position.size()), "weak particles remain in the solve");
        check(weak.initial_mean > 0, "weak fixture exercises a fresh pressure update");
        check(solver.invalidate_unsupported_history(geometry) == 0, "weak updates are not cached");
    }

    // Reconnection starts cold for either stage, while normal iteration remains
    // enabled. Equality before/after warming detects any resurrected coefficient.
    p.position[1].x() = .55;
    for (auto &velocity : p.velocity) velocity.setZero();
    geometry.rebuild(p, empty);
    const auto rejoined = density
        ? solver.solve_density(p, geometry, walls, .001, c.mass(), step)
        : solver.solve_divergence(p, geometry, walls, .001, c.mass(), step);
    near(rejoined.after_warm_mean, rejoined.initial_mean, 1e-14, "reconnected pair has no stale warm guess");
    check(rejoined.converged, "reconnected projection converges");
    check(step.wall_contacts == 0, "history regression is independent of contact");
}

/** Per-stage warm-start weights. Uses a 2D approaching pair, far from walls. */
struct PairFixture {
    Config<2> c;
    BoundarySamples<2> empty;
    Particles<2> p;
    SphOperators<2> geometry;
    TankBoundaries<2> walls;
    StepStats<2> step;
    PairFixture() : c(make_config()), geometry(c, empty), walls(c) {
        p.position = {Vec2(.5, .5), Vec2(.55, .5)};
        p.velocity = {Vec2::Zero(), Vec2::Zero()};
        geometry.rebuild(p, empty);
        walls.reset_contacts(2);
    }
    static Config<2> make_config() {
        Config<2> c;
        c.tank = {Vec2::Zero(), Vec2::Ones()};
        c.block = {Vec2::Constant(.4), Vec2::Constant(.6)};
        c.spacing = c.boundary_spacing = .025;
        c.support_radius = .1;
        return c;
    }
    void approach(double speed) {
        p.velocity = {Vec2(speed, 0), Vec2(-speed, 0)};
    }
};

SolverSettings weighted(double divergence_scale) {
    SolverSettings s{1e-12, 1e-12, .25, 0, 0, 200, true};
    s.divergence_warm_start_scale = divergence_scale;
    return s;
}

void divergence_warm_scale_test() {
    // The applied warm guess is linear in its weight. A strongly approaching
    // pair stays compressing after the guess, so the residual change is exact.
    std::vector<double> reduction;
    for (double scale : {0.0, 0.5, 1.0}) {
        PairFixture f;
        DfsphSolver<2> solver(weighted(scale));
        f.approach(1);
        const auto first = solver.solve_divergence(f.p, f.geometry, f.walls, .001, f.c.mass(), f.step);
        check(first.converged && first.iterations > 0, "first solve creates divergence history");
        f.approach(3);
        const auto second = solver.solve_divergence(f.p, f.geometry, f.walls, .001, f.c.mass(), f.step);
        check(second.after_warm_mean > 0, "pair still compresses after the warm guess");
        reduction.push_back(second.initial_mean - second.after_warm_mean);
    }
    near(reduction[0], 0, 0, "zero weight applies no divergence warm guess");
    check(reduction[2] > 0, "full weight applies the divergence warm guess");
    near(reduction[1], .5 * reduction[2], 1e-12, "half weight applies half the guess");
}

void density_warm_scale_test() {
    // Density weight 0 must equal a cold density stage bitwise, although the
    // history is still recorded. Weight 1 must still differ (history is used).
    auto run = [](bool warm, double scale) {
        auto c = scene();
        c.warm_start = warm;
        c.density_warm_start_scale = scale;
        c.max_iterations = 3;
        Simulation<2> sim(c);
        for (auto &x : sim.particles().position)
            x = Vec2(.55, .55) + .98 * (x - Vec2(.55, .55));
        sim.refresh_geometry();
        for (int round = 0; round < 2; ++round) {
            for (auto &v : sim.particles().velocity)
                v.setZero();
            sim.project_density(.001);
        }
        return sim.particles().velocity;
    };
    const auto cold = run(false, 1.0);
    check(run(true, 0.0) == cold, "zero density weight equals a cold density stage");
    check(run(true, 1.0) != cold, "full density weight reuses the history");
}

void warm_scale_config_test() {
    auto j = scene().json();
    near(Config<2>::parse(j).density_warm_start_scale, 1.0, 0, "density weight defaults to 1");
    near(Config<2>::parse(j).divergence_warm_start_scale, 1.0, 0, "divergence weight defaults to 1");
    j["solver"]["density_warm_start_scale"] = .75;
    j["solver"]["divergence_warm_start_scale"] = .5;
    const auto parsed = Config<2>::parse(j);
    near(parsed.density_warm_start_scale, .75, 0, "density weight round trips");
    near(parsed.divergence_warm_start_scale, .5, 0, "divergence weight round trips");
    const auto again = Config<2>::parse(parsed.json());
    check(again.density_warm_start_scale == .75 && again.divergence_warm_start_scale == .5,
          "resolved config reruns with the same weights");
    for (const char *key : {"density_warm_start_scale", "divergence_warm_start_scale"})
        for (double bad : {-.1, 1.5}) {
            auto k = scene().json();
            k["solver"][key] = bad;
            bool rejected = false;
            try { Config<2>::parse(k); } catch (const std::exception &) { rejected = true; }
            check(rejected, "warm-start weight outside [0, 1] is rejected");
        }
}

void migration_test() {
    auto j = scene().json();
    j["solver"]["min_divergence_neighbors"] = 0;
    Config<2>::parse(j);
    j["solver"]["min_divergence_neighbors"] = 6;
    bool rejected = false;
    try {
        Config<2>::parse(j);
    } catch (const std::exception &e) {
        rejected = std::string(e.what()).find("retired") != std::string::npos;
    }
    check(rejected, "nonzero retired cutoff produces migration message");
    check(Config<2>::parse(scene().json()).warm_start == false, "cold-start setting round trips");
    // The threshold is an experiment control, not a hidden particle-count rule.
    j = scene().json();
    j["solver"]["warm_start_min_response"] = .002;
    near(Config<2>::parse(j).warm_start_min_response, .002, 0, "history threshold round trips");
    j["solver"]["warm_start_min_response"] = -1;
    rejected = false;
    try { Config<2>::parse(j); } catch (const std::exception &) { rejected = true; }
    check(rejected, "negative history threshold is rejected");
}
} // namespace
int main() {
    try {
        literal_paper_test();
        static_boundary_paper_test();
        static_boundary_floor_test();
        sparse_and_singular_test();
        warm_start_test();
        zero_compression_warm_test<2>();
        zero_compression_warm_test<3>();
        warm_timestep_and_separation_test();
        changing_support_warm_test();
        constraint_response_test<2>();
        constraint_response_test<3>();
        for (bool isolate : {false, true})
            for (bool density : {false, true}) {
                history_loss_test<2>(isolate, density);
                history_loss_test<3>(isolate, density);
            }
        migration_test();
        divergence_warm_scale_test();
        density_warm_scale_test();
        warm_scale_config_test();
        std::cout
            << "DFSPH paper equations, floor, sparse support, warm release and migration passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
