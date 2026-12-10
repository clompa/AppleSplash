#include "boundary_sampling.h"
#include "output.h"
#include "rigid_geometry.h"
#include "timestep.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}

Config<2> scene(BodyShape shape = BodyShape::Rectangle) {
    // A well-resolved body immersed in a small lattice keeps independent sums cheap.
    Config<2> c;
    c.tank = {{0, 0}, {1.2, 1}};
    c.block = {{0.4, 0.4}, {0.7, 0.7}};
    c.gravity = Vec2::Zero();
    ObjectConfig<2> object;
    object.id = "obstacle";
    object.position = {0.55, 0.55};
    object.radius = 0.08;
    object.size = {0.16, 0.08};
    object.density = 600;
    object.angle = 0.4;
    // Constant prescribed rates exercise both translation and rotation together.
    object.linear_velocity = {0.03, -0.02};
    object.angular_velocity = 1.5;
    object.shape = shape;
    object.motion = BodyMotion::Kinematic;
    c.objects.push_back(object);
    c.validate();
    return c;
}

void configuration_and_geometry() {
    auto c = scene();
    check(Config<2>::parse(c.json()).json() == c.json(), "rectangle round trip");
    auto rejects = [](Json input) {
        try { Config<2>::parse(input); } catch (const std::exception &) { return; }
        throw std::runtime_error("invalid object accepted");
    };
    auto bad = c.json();
    bad["scene"]["objects"][0]["radius"] = 0.08;
    rejects(bad); // Shape-specific keys must not be silently ignored.
    bad = c.json();
    bad["scene"]["objects"][0]["size"] = {0.02, 0.08};
    rejects(bad);
    bad = c.json();
    bad["scene"]["objects"][0]["position"] = {0.55, 0.01};
    rejects(bad);

    // The same signed-distance rule defines rotated physical exclusion and
    // rounded clearance near corners. Above the open rim remains a valid scene.
    const auto &object = c.objects[0];
    check(object_distance(object.position, object) < 0, "center is inside rectangle");
    const Vec2 corner = 0.5 * object.size;
    const Vec2 probe = object.position + rotate(corner + Vec2(0.003, 0.004), object.angle);
    check(std::abs(object_distance(probe, object) - 0.005) < 1e-14, "corner distance");
    Simulation<2> sim(c);
    for (const auto &point : sim.particles().position)
        check(object_distance(point, object) >= 0.5*c.spacing, "rotated initial exclusion");
    c.objects[0].position.y() = 1.3;
    c.expected_count.reset();
    c.validate();

    // Edges include their start and omit their end. This includes all four inset
    // corners exactly once, with no duplicate samples anywhere on the perimeter.
    const double offset = c.boundary_offset();
    const auto ring = sample_rectangle_surface(object.size, c.boundary_spacing, offset);
    const auto corners = rectangle_corners(object.size - Vec2::Constant(2*offset));
    for (const auto &point : corners)
        check(std::count(ring.begin(), ring.end(), point) == 1, "corner occurs once");
    for (std::size_t i = 0; i < ring.size(); ++i) {
        check((ring[i] - ring[(i+1)%ring.size()]).norm() <= c.boundary_spacing + 1e-14,
              "target edge spacing");
        for (std::size_t j = i+1; j < ring.size(); ++j)
            check((ring[i] - ring[j]).norm() > 1e-14, "no duplicated corner");
    }
}

void kinematics_and_normalization() {
    for (auto shape : {BodyShape::Circle, BodyShape::Rectangle}) {
        const auto c = scene(shape);
        SceneBoundaries<2> boundaries(c);
        const auto initial_volumes = boundaries.samples().volume;
        boundaries.set_time(0.2);
        const auto &body = boundaries.bodies()[1];
        check((body.position - c.objects[0].position - 0.2*c.objects[0].linear_velocity).norm() < 1e-14,
              "prescribed translation");
        check(std::abs(body.angle - c.objects[0].angle - 0.2*c.objects[0].angular_velocity) < 1e-14,
              "prescribed rotation");

        // Independent finite differences of rotating local samples verify WORLD
        // lever arms. At this placement no other body lies within kernel support.
        SceneBoundaries<2> plus(c), minus(c);
        plus.set_time(0.2 + 1e-6);
        minus.set_time(0.2 - 1e-6);
        const auto &samples = boundaries.samples();
        for (std::size_t b = 0; b < samples.position.size(); ++b) {
            const Vec2 difference = (plus.samples().position[b] - minus.samples().position[b]) / 2e-6;
            check((difference - samples.velocity[b]).norm() < 1e-9, "point velocity derivative");
            check(std::abs(samples.volume[b]/initial_volumes[b] - 1) < 1e-12,
                  "isolated rigid normalization invariant");
        }
    }

    // Approach a wall: normalization must include both adjoining rectangle edges
    // AND tank samples. At least one tank weight must change as the gap shrinks.
    auto c = scene();
    c.objects[0].position = {0.55, 0.10};
    c.objects[0].angle = 0;
    c.objects[0].angular_velocity = 0;
    c.objects[0].linear_velocity = {0, -0.1};
    SceneBoundaries<2> boundaries(c);
    const auto before = boundaries.samples().volume;
    boundaries.set_time(0.6);
    const auto &samples = boundaries.samples();
    CubicSpline2D kernel(c.support_radius);
    bool tank_changed = false;
    for (std::size_t b = 0; b < samples.position.size(); ++b) {
        double sum = 0;
        for (const auto &point : samples.position)
            sum += kernel.value((samples.position[b] - point).norm());
        check(std::abs(samples.volume[b]*sum - 1) < 1e-12, "combined moving normalization");
        tank_changed |= samples.body_id[b] == 0 && std::abs(samples.volume[b]-before[b]) > 1e-12;
    }
    check(tank_changed, "nearby object updates tank weights too");
}

std::vector<double> reference_density(const Config<2> &c, const Positions2 &fluid, const BoundarySamples<2> &boundary) {
    CubicSpline2D kernel(c.support_radius);
    std::vector<double> result(fluid.size(), 0.0);
    // All-pairs reference: no production neighbor lists, no cached gradients.
    for (std::size_t i = 0; i < fluid.size(); ++i) {
        for (const auto &point : fluid)
            result[i] += c.particle_volume() * kernel.value((fluid[i]-point).norm());
        for (std::size_t b = 0; b < boundary.position.size(); ++b)
            result[i] += boundary.volume[b] * kernel.value((fluid[i]-boundary.position[b]).norm());
    }
    return result;
}

void relative_rate_and_grid() {
    const auto c = scene();
    Simulation<2> sim(c);
    auto p = sim.particles();
    SceneBoundaries<2> moving(c);
    moving.set_time(0.5); // Cross search cells, rather than testing only the initial grid.
    const auto boundary = moving.samples();
    SphOperators<2> operators(c, sim.boundaries());
    for (std::size_t i = 0; i < p.velocity.size(); ++i)
        p.velocity[i] = {0.1*std::sin(i), 0.1*std::cos(i)};
    operators.rebuild(p, boundary);
    const auto original_rate = p.density_rate;

    // Differentiate density while BOTH fluid and boundary move at their current
    // velocities. Freeze V_b: the implemented continuity omits dV_b/dt explicitly.
    auto xp = p.position, xm = p.position;
    auto bp = boundary, bm = boundary;
    constexpr double epsilon = 1e-6;
    for (std::size_t i = 0; i < xp.size(); ++i) {
        xp[i] += epsilon*p.velocity[i];
        xm[i] -= epsilon*p.velocity[i];
    }
    for (std::size_t b = 0; b < bp.position.size(); ++b) {
        bp.position[b] += epsilon*boundary.velocity[b];
        bm.position[b] -= epsilon*boundary.velocity[b];
    }
    const auto plus = reference_density(c, xp, bp), minus = reference_density(c, xm, bm);
    const auto density = reference_density(c, p.position, boundary);
    double error = 0;
    for (std::size_t i = 0; i < xp.size(); ++i) {
        error = std::max(error, std::abs((plus[i]-minus[i])/(2*epsilon) - original_rate[i]));
        check(std::abs(p.density_ratio[i]-density[i]) < 1e-12, "moving boundary search refresh");
    }
    check(error < 1e-7, "relative continuity finite differences");
    std::cout << "moving rectangle continuity max error: " << error << '\n';

    // A common translation added to EVERY velocity must leave all relative rates
    // unchanged, including the tank samples in this operator-only diagnostic.
    auto translated = boundary;
    for (auto &v : p.velocity) v += Vec2(0.2, -0.3);
    for (auto &v : translated.velocity) v += Vec2(0.2, -0.3);
    operators.rebuild(p, translated);
    for (std::size_t i = 0; i < p.velocity.size(); ++i)
        check(std::abs(p.density_rate[i]-original_rate[i]) < 1e-12, "common translation invariance");
}

void corner_support_and_pressure() {
    auto c = scene();
    Simulation<2> sim(c);
    const auto &object = c.objects[0];
    double minimum = 10.0, maximum = 0.0;
    std::size_t count = 0;

    // Measure startup support near the PHYSICAL corners. This deliberately has
    // no target of density=1: normalization is not a calibration of our offset.
    for (std::size_t i = 0; i < sim.particles().position.size(); ++i) {
        const Vec2 local = rotate(sim.particles().position[i] - object.position, -object.angle);
        if ((local.cwiseAbs() - 0.5*object.size).norm() < c.support_radius) {
            minimum = std::min(minimum, sim.particles().density_ratio[i]);
            maximum = std::max(maximum, sim.particles().density_ratio[i]);
            ++count;
        }
    }
    check(count > 0 && std::isfinite(minimum + maximum), "corner support measured");
    std::cout << "rectangle corner startup: " << count << " samples; density ratio "
              << minimum << " .. " << maximum << '\n';

    // Prescribed normal motion produces compression even with initially still
    // water. The divergence projection must respond, while leaving the body fixed.
    auto positive_rate = [&]() {
        double sum = 0;
        for (double rate : sim.particles().density_rate) sum += std::max(rate, 0.0);
        return sum;
    };
    const double before = positive_rate();
    check(before > 0, "moving boundary creates relative compression");
    const auto pose = sim.rigid_bodies()[1].position;
    sim.project_divergence(0.001);
    check(positive_rate() < before, "pressure reduces moving-boundary compression");
    check(sim.rigid_bodies()[1].position == pose, "pressure does not integrate prescribed pose");
}

void timestep_and_recording() {
    auto c = scene();
    c.block = {{0.05, 0.05}, {0.25, 0.25}}; // Dry prescribed body; isolate motion/replay.
    c.duration = 0.004;
    c.frame_interval = 0.001;
    c.adaptive = true;
    Simulation<2> sim(c);
    const auto dir = std::filesystem::temp_directory_path() /
        ("apple_kinematic_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    {
        Recorder<2> recorder(dir, sim);
        recorder.record(sim);
        while (!sim.finished()) { sim.step(); recorder.record(sim); }
        check(recorder.finish(sim)["status"] == "completed", "dry prescribed run completes");
    }

    // The final pose must come from its frame, not reconstructed initial geometry.
    const auto frame = read_frame<2>(dir / "frames/frame_000004.csv", sim.time());
    check(frame.bodies.size() == 2, "recorded body count");
    check((frame.bodies[1].position - sim.rigid_bodies()[1].position).norm() < 1e-14, "pose round trip");
    check(frame.bodies[1].angle == sim.rigid_bodies()[1].angle, "angle round trip");
    check(frame.bodies[1].angular_velocity == c.objects[0].angular_velocity, "angular rate round trip");
    const auto reference = reference_density(c, sim.particles().position, sim.boundaries());
    for (std::size_t i = 0; i < reference.size(); ++i)
        check(std::abs(reference[i]-sim.particles().density_ratio[i]) < 1e-12, "end-pose diagnostics fresh");
    std::filesystem::remove_all(dir);

    // Divergence-off still advances boundaries and refreshes end-pose fields.
    c.divergence_correction = false;
    Simulation<2> off(c);
    off.step();
    const auto off_density = reference_density(c, off.particles().position, off.boundaries());
    for (std::size_t i = 0; i < off_density.size(); ++i)
        check(std::abs(off_density[i]-off.particles().density_ratio[i]) < 1e-12,
              "disabled divergence retains fresh moving geometry");

    // A fast corner must limit dt even with quiescent fluid and no translation.
    auto bodies = sim.rigid_bodies();
    bodies[1].angular_velocity = 100;
    const double radius = 0.5*bodies[1].size.norm();
    const double dt = choose_timestep(c, sim.particles(), 0, c.initial_dt, 0, bodies);
    check(dt <= c.cfl*c.spacing/(100*radius), "rotating surface CFL bound");
    c.adaptive = false;
    bool rejected = false;
    try { choose_timestep(c, sim.particles(), 0, c.initial_dt, 0, bodies); }
    catch (const std::exception &) { rejected = true; }
    check(rejected, "unsafe fixed boundary timestep rejected");
}
} // namespace

int main() {
    try {
        configuration_and_geometry();
        kinematics_and_normalization();
        relative_rate_and_grid();
        corner_support_and_pressure();
        timestep_and_recording();
        std::cout << "Prescribed-motion geometry, continuity, normalization and replay checks passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
