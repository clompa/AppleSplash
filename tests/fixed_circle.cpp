#include "boundary_sampling.h"
#include "output.h"
#include "scene_initialization.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}

Config<2> circle_scene() {
    Config<2> c;
    c.objects.push_back({"obstacle", {0.25, 0.30}, 0.08, 600.0, 0.37});
    c.validate();
    return c;
}

void rejects(const Json &j) {
    try {
        Config<2>::parse(j);
    } catch (const std::exception &) {
        return;
    }
    throw std::runtime_error("invalid circle scene was accepted");
}

void configuration_checks() {
    const Config<2> c = circle_scene();
    const auto resolved = c.json();
    check(Config<2>::parse(resolved).json() == resolved, "object configuration round trip");

    // Missing/empty definitions are equivalent; default pose rates are explicit
    // on serialization, while unsupported requested behavior must fail clearly.
    auto empty = Config<2>{}.json();
    empty["scene"]["objects"] = Json::array();
    check(Config<2>::parse(empty).json() == Config<2>{}.json(), "empty objects preserve defaults");
    auto defaults = resolved;
    for (const auto *field : {"angle", "linear_velocity", "angular_velocity", "motion"})
        defaults["scene"]["objects"][0].erase(field);
    check(Config<2>::parse(defaults).objects[0].angle == 0.0, "optional pose defaults");

    // Each mutation isolates a schema or semantic error from an otherwise valid input.
    auto invalid_object = [&](const char *field, Json value) {
        auto invalid = resolved;
        invalid["scene"]["objects"][0][field] = value;
        rejects(invalid);
    };
    invalid_object("shape", "box");
    invalid_object("motion", "unsupported");
    invalid_object("id", "");
    invalid_object("id", "tank");
    invalid_object("radius", -0.1);
    invalid_object("radius", c.boundary_offset());
    invalid_object("density", 0);
    invalid_object("linear_velocity", Json::array({0, 1}));
    invalid_object("angular_velocity", 1);
    invalid_object("raduis", 0.08);

    // Reject unsupported array sizes, wall overlap and incorrect retained counts.
    auto invalid = resolved;
    invalid["scene"]["objects"].push_back(invalid["scene"]["objects"][0]);
    rejects(invalid);
    invalid = resolved;
    invalid["scene"]["objects"] = Json::object();
    rejects(invalid);
    invalid_object("position", Json::array({0.01, 0.3}));
    invalid_object("position", Json::array({-0.05, 1.05})); // Overlaps the upper-left endpoint.
    invalid = resolved;
    invalid["sampling"]["expected_particle_count"] = c.lattice_size();
    rejects(invalid);

    // Programmatic configs can contain NaN/Inf, unlike standard JSON text.
    Config<2> nonfinite = c;
    nonfinite.objects[0].angle = std::numeric_limits<double>::infinity();
    bool rejected = false;
    try { nonfinite.validate(); } catch (const std::exception &) { rejected = true; }
    check(rejected, "nonfinite pose rejected");
}

void placement_and_count_checks() {
    const auto c = circle_scene();
    const Simulation<2> sim(c);
    const auto &points = sim.particles().position;
    check(points.size() == c.particle_count() && points.size() < c.lattice_size(),
          "actual count excludes occupied cells");
    check(c.json()["sampling"]["expected_particle_count"] == points.size(), "resolved actual count");
    check(sample_initial_fluid(c) == points, "one generation/counting convention");
    for (const auto &point : points)
        check((point - c.objects[0].position).norm() >= c.objects[0].radius + 0.5 * c.spacing,
              "initial fluid clearance");

    // Above the open rim is valid. Exclusion must not change the requested block,
    // introduce holes elsewhere, or treat the tank as a closed rectangular box.
    Config<2> above = c;
    above.objects[0].position = {0.25, 1.2};
    above.validate();
    check(above.particle_count() == above.lattice_size(), "dry object excludes no fluid");
    Config<2> full = c;
    full.block = {{0.24, 0.29}, {0.26, 0.31}};
    bool rejected = false;
    try { full.validate(); } catch (const std::exception &) { rejected = true; }
    check(rejected, "no-fluid scene rejected");
}

void samples_and_weights_checks() {
    const auto c = circle_scene();
    const SceneBoundaries<2> scene(c);
    const auto &samples = scene.samples();
    check(scene.bodies().size() == 2 && scene.bodies()[0].id == "tank" &&
          scene.bodies()[1].id == "obstacle", "stable body ownership");
    const auto ring = sample_circle_surface(c.objects[0].radius, c.boundary_spacing, c.boundary_offset());
    const double radius = c.objects[0].radius - c.boundary_offset();
    check(ring.size() == std::max(3.0, std::ceil(2 * std::acos(-1.0) * radius / c.boundary_spacing)),
          "uniform ring sample count");
    check(ring == sample_circle_surface(c.objects[0].radius, c.boundary_spacing, c.boundary_offset()),
          "deterministic sampling");

    // Reconstruct the rigid transform independently and check every cyclic gap.
    const auto &body = scene.bodies()[1];
    std::size_t local_id = 0;
    for (std::size_t b = 0; b < samples.position.size(); ++b) {
        check(samples.velocity[b].isZero(0.0), "fixed sample velocity");
        if (samples.body_id[b] != 1)
            continue;
        const auto &local = ring.at(local_id++);
        const Vec2 rotated(std::cos(body.angle)*local.x() - std::sin(body.angle)*local.y(),
                           std::sin(body.angle)*local.x() + std::cos(body.angle)*local.y());
        check((samples.local_position[b] - local).norm() < 1e-14, "body-local samples");
        check((samples.position[b] - body.position - rotated).norm() < 1e-14, "world transform");
        check(std::abs(local.norm() - radius) < 1e-14, "inward ring radius");
    }
    check(local_id == ring.size(), "all ring samples have circle ownership");
    for (std::size_t b = 0; b < ring.size(); ++b) {
        const double gap = (ring[b] - ring[(b + 1) % ring.size()]).norm();
        check(gap > 0 && gap <= c.boundary_spacing, "no duplicate endpoint or oversized gap");
    }

    // Move the circle close to the floor. An independent all-pairs reference must
    // include BOTH owners, not normalize each body separately near another wall.
    Config<2> near_wall = c;
    near_wall.objects[0].position.y() = 0.081;
    const SceneBoundaries<2> combined(near_wall);
    const auto &all = combined.samples();
    CubicSpline2D kernel(c.support_radius);
    for (std::size_t b = 0; b < all.position.size(); ++b) {
        double sum = 0;
        for (const auto &point : all.position)
            sum += kernel.value((all.position[b] - point).norm());
        check(std::isfinite(all.volume[b]) && all.volume[b] > 0, "finite positive V_b");
        check(std::abs(all.volume[b] * sum - 1.0) < 1e-12, "combined Akinci normalization");
    }
    Config<2> heavier = c;
    heavier.objects[0].density *= 3;
    check(SceneBoundaries<2>(heavier).samples().volume == samples.volume,
          "physical material density does not change boundary weights");
}

void pressure_and_startup_checks() {
    // Record curved-surface startup support as a measurement, not a target of 1.
    // A short step in each mode checks integration only, not long-run containment.
    for (bool divergence : {true, false}) {
        auto c = circle_scene();
        c.divergence_correction = divergence;
        Simulation<2> sim(c);
        double minimum = 10, maximum = 0;
        std::size_t near_count = 0;
        for (std::size_t i = 0; i < sim.particles().position.size(); ++i) {
            const double distance = (sim.particles().position[i] - c.objects[0].position).norm();
            if (distance < c.objects[0].radius + c.support_radius) {
                minimum = std::min(minimum, sim.particles().density_ratio[i]);
                maximum = std::max(maximum, sim.particles().density_ratio[i]);
                ++near_count;
            }
        }
        check(near_count > 0, "curved startup support measured");
        std::cout << "circle startup: " << near_count << " nearby particles; density ratio "
                  << minimum << " .. " << maximum << '\n';

        // Fixed poses and samples must survive pressure operations unchanged.
        const auto initial_samples = sim.boundaries().position;
        sim.step();
        check(sim.stats().density.converged, "circle density projection converges");
        check(!divergence || sim.stats().divergence.converged, "circle divergence projection converges");
        check(sim.boundaries().position == initial_samples, "fixed body stays fixed");
        for (const auto &velocity : sim.particles().velocity)
            check(velocity.allFinite(), "finite first-step velocity");
    }
}
} // namespace

int main() {
    try {
        configuration_checks();
        placement_and_count_checks();
        samples_and_weights_checks();
        pressure_and_startup_checks();
        std::cout << "Fixed circle configuration, sampling, weights and initialization passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
