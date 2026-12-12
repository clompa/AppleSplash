#include "bullet_rigid_world_3d.h"
#include "mesh_geometry.h"
#include "rigid_frame_3d.h"
#include "rigid_geometry.h"
#include "rigid_mass.h"
#include "simulation.h"
#include "timestep.h"
#include <Eigen/LU>
#include <iostream>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
void near(double actual, double expected, double tolerance, const char *message) {
    if (std::abs(actual - expected) > tolerance)
        throw std::runtime_error(std::string(message) + ": " + std::to_string(actual));
}

/** An analytic rectangular solid in rotated asset axes. Its full body tensor
 * has nonzero off-diagonals, so dropping them cannot pass the impulse tests.
 * Fixtures are in memory: runtime asset validation is tested in mesh_asset.cpp.
 */
std::shared_ptr<const MeshAsset> box_asset() {
    auto asset = std::make_shared<MeshAsset>();
    const Vec3 size(0.08, 0.06, 0.04), half = 0.5 * size;
    const Eigen::Matrix3d r = Eigen::AngleAxisd(0.5, Vec3(1, 2, 3).normalized()).toRotationMatrix();
    for (const auto &v : Positions3{{-1, -1, -1},
                                    {1, -1, -1},
                                    {1, 1, -1},
                                    {-1, 1, -1},
                                    {-1, -1, 1},
                                    {1, -1, 1},
                                    {1, 1, 1},
                                    {-1, 1, 1}})
        asset->physical.vertices.push_back(r * v.cwiseProduct(half));
    asset->physical.triangles = {{0, 2, 1}, {0, 3, 2}, {4, 5, 6}, {4, 6, 7}, {0, 1, 5}, {0, 5, 4},
                                 {3, 7, 6}, {3, 6, 2}, {0, 4, 7}, {0, 7, 3}, {1, 2, 6}, {1, 6, 5}};

    // Sample the inset box shell without duplicated edges, independently of the
    // collision hull. Both representations keep the original physical COM.
    const Vec3 inset = half - Vec3::Constant(0.002);
    std::array<std::vector<double>, 3> levels;
    for (int axis = 0; axis < 3; ++axis) {
        const int n = static_cast<int>(std::ceil(2 * inset[axis] / 0.01));
        for (int i = 0; i <= n; ++i)
            levels[axis].push_back(-inset[axis] + 2 * inset[axis] * i / n);
    }
    for (std::size_t x = 0; x < levels[0].size(); ++x)
        for (std::size_t y = 0; y < levels[1].size(); ++y)
            for (std::size_t z = 0; z < levels[2].size(); ++z)
                if (x == 0 || y == 0 || z == 0 || x + 1 == levels[0].size() ||
                    y + 1 == levels[1].size() || z + 1 == levels[2].size())
                    asset->samples.push_back(r * Vec3(levels[0][x], levels[1][y], levels[2][z]));

    // Exact uniform-box properties, rotated into these same asset coordinates.
    asset->physical_volume = size.prod();
    asset->reference_density = 1;
    asset->reference_mass = asset->physical_volume;
    const Vec3 diagonal =
        (asset->physical_volume / 12) * Vec3(size.y() * size.y() + size.z() * size.z(),
                                             size.x() * size.x() + size.z() * size.z(),
                                             size.x() * size.x() + size.y() * size.y());
    asset->reference_inertia = r * diagonal.asDiagonal() * r.transpose();
    asset->sample_spacing = 0.01;
    asset->inward_offset = 0.002;
    prepare_mesh_geometry(*asset);
    return asset;
}

/** Small wet scene; dry tests move the fluid block away from the rigid body. */
Config<3> scene(BodyMotion motion = BodyMotion::Dynamic) {
    Config<3> c;
    c.tank = {{0, 0, 0}, {0.4, 0.4, 0.4}};
    c.block = {{0.12, 0.12, 0.12}, {0.28, 0.28, 0.28}};
    c.spacing = c.boundary_spacing = 0.02;
    c.support_radius = 0.04;
    c.gravity.setZero();
    c.initial_dt = c.max_dt = 0.0005;
    c.duration = 0.001;
    c.max_iterations = 1000;
    c.divergence_tolerance = 0.001;
    ObjectConfig<3> object;
    object.id = "box";
    object.motion = motion;
    object.asset = box_asset();
    object.position = {0.2, 0.2, 0.2};
    object.orientation = Eigen::Quaterniond(Eigen::AngleAxisd(0.3, Vec3(2, 1, -1).normalized()));
    object.density = 1200;
    object.size = object.asset->bounds.max - object.asset->bounds.min;
    for (const auto &v : object.asset->physical.vertices)
        object.radius = std::max(object.radius, v.norm());
    c.objects.push_back(object);
    c.validate();
    return c;
}

/** Check the physical tensor decomposition and instantaneous impulse response
 * before gravity, integration or gyroscopic evolution can change the result.
 */
void inertia_and_impulses() {
    const auto c = scene();
    SceneBoundaries<3> boundaries(c);
    const auto initial = boundaries.bodies();
    const auto &before = initial[1];
    const auto frame = principal_frame(before.inertia);
    near((frame.body_from_principal * frame.inertia.asDiagonal() *
              frame.body_from_principal.transpose() -
          before.inertia)
             .norm(),
         0, 1e-16, "full inertia reconstructed");
    near(frame.body_from_principal.determinant(), 1, 1e-12, "principal frame is right handed");
    check(std::abs(before.inertia(0, 1)) > 1e-8, "fixture has an off-diagonal inertia");

    // Density scales mass and the full tensor but leaves geometric V_b alone.
    auto heavy_config = c;
    heavy_config.objects[0].density *= 2;
    SceneBoundaries<3> heavy(heavy_config);
    near(heavy.bodies()[1].mass, 2 * before.mass, 1e-14, "density scales mass");
    near((heavy.bodies()[1].inertia - 2 * before.inertia).norm(), 0, 1e-16,
         "density scales inertia");
    check(heavy.samples().volume == boundaries.samples().volume, "material does not scale V_b");
    PressureReactions<3> density, divergence;
    density.reset(initial);
    divergence.reset(initial);
    density.bodies[1].origin += Vec3(0.01, -0.02, 0.03);
    density.bodies[1].iterations.linear = {0.002, -0.001, 0.003};
    density.bodies[1].iterations.angular = {1e-5, -2e-5, 3e-5};
    divergence.bodies[1].warm_start.linear = {-0.001, 0.002, 0};
    const auto d = density.bodies[1].total(), v = divergence.bodies[1].total();
    const Vec3 j = d.linear + v.linear;
    const Vec3 l =
        d.angular + v.angular + (density.bodies[1].origin - before.position).cross(d.linear);

    // Check before integration introduces timestep error into angular response.
    BulletRigidWorld3D world(c, initial);
    world.apply_pressure(density, divergence);
    const auto after = world.snapshot()[1];
    const Eigen::Matrix3d r = before.orientation.toRotationMatrix();
    const Vec3 expected_spin = r * before.inertia.inverse() * r.transpose() * l;
    near((after.linear_velocity - j / before.mass).norm(), 0, 1e-12, "linear impulse response");
    near((after.angular_velocity - expected_spin).norm(), 0, 1e-11,
         "full rotated inertia response");
    near((after.orientation.toRotationMatrix() - r).norm(), 0, 1e-12,
         "asset pose survives principal-frame conversion");
}

/** Dry free fall through the SHARED simulation loop verifies gravity is applied
 * once, not once by fluid prediction and again by the physical solid solver.
 */
void dry_motion() {
    auto c = scene();
    c.block = {{0.02, 0.02, 0.02}, {0.06, 0.06, 0.06}};
    c.gravity = {0.1, -1, 0.2};
    c.duration = 0.01;
    c.objects[0].linear_velocity = {0.02, -0.01, 0.03};
    c.objects[0].angular_velocity = {0.6, 0.2, 0.3};
    Simulation<3> sim(c);
    const auto before = sim.rigid_bodies()[1];
    while (!sim.finished())
        sim.step();
    const auto &after = sim.rigid_bodies()[1];
    near((after.linear_velocity - before.linear_velocity - c.duration * c.gravity).norm(), 0, 1e-12,
         "physical gravity once");
    const Vec3 expected = before.position + c.duration * before.linear_velocity +
                          0.5 * c.gravity * (c.duration * c.duration + c.duration * c.initial_dt);
    near((after.position - expected).norm(), 0, 1e-12, "discrete spatial free fall");
    near(after.orientation.norm(), 1, 1e-12, "dynamic quaternion stays normalized");
    check((after.orientation.toRotationMatrix() - before.orientation.toRotationMatrix()).norm() >
              0.001,
          "spatial orientation advances");
    for (const auto *stage : {&sim.stats().density_pressure, &sim.stats().divergence_pressure})
        check(stage->bodies[1].total().applied_pairs == 0, "dry body has no fluid impulses");
}

/** A noncommuting initial orientation catches multiplication on the wrong side.
 * A finite difference independently verifies v_sample = V + omega cross r.
 */
void prescribed_motion() {
    auto c = scene(BodyMotion::Kinematic);
    c.block = {{0.02, 0.02, 0.02}, {0.06, 0.06, 0.06}};
    c.objects[0].linear_velocity = {0.01, -0.02, 0.03};
    c.objects[0].angular_velocity = {0.4, 0.8, -0.3};
    Simulation<3> sim(c);
    const auto initial = sim.rigid_bodies()[1];
    while (!sim.finished())
        sim.step();
    const auto &body = sim.rigid_bodies()[1];
    near((body.position - initial.position - c.duration * initial.linear_velocity).norm(), 0, 1e-13,
         "prescribed spatial translation");
    // Differentiate world positions instead of repeating the velocity formula.
    const double epsilon = 1e-7;
    auto earlier = initial, later = initial;
    advance_kinematic(earlier, initial, c.duration - epsilon);
    advance_kinematic(later, initial, c.duration + epsilon);
    for (std::size_t b = 0; b < sim.boundaries().position.size(); ++b) {
        if (sim.boundaries().body_id[b] != 1)
            continue;
        const Vec3 &local = sim.boundaries().local_position[b];
        const Vec3 derivative = (later.position + later.orientation * local - earlier.position -
                                 earlier.orientation * local) /
                                (2 * epsilon);
        near((sim.boundaries().velocity[b] - derivative).norm(), 0, 1e-8,
             "rotating sample velocity");
    }
}

/** Solid-only contact against each of the five walls. The physical box is
 * aligned in world space despite its rotated asset/principal coordinates.
 */
void wall_contacts() {
    const std::array<Vec3, 5> normals{{{0, 1, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}};
    const std::array<Vec3, 5> centers{
        {{.2, .032, .2}, {.042, .2, .2}, {.358, .2, .2}, {.2, .2, .022}, {.2, .2, .378}}};
    for (std::size_t wall = 0; wall < normals.size(); ++wall) {
        auto c = scene();
        c.objects[0].position = centers[wall];
        c.objects[0].orientation =
            Eigen::Quaterniond(Eigen::AngleAxisd(-0.5, Vec3(1, 2, 3).normalized()));
        c.objects[0].linear_velocity = -0.5 * normals[wall];
        SceneBoundaries<3> initial(c);
        BulletRigidWorld3D world(c, initial.bodies());
        bool touched = false;
        for (int step = 0; step < 20; ++step) {
            RigidContactStats<3> stats;
            world.step(0.001, stats);
            check(stats.step_completed, "spatial contact step completes");
            for (const auto &event : stats.events) {
                check(event.wall == wall, "spatial wall ID matches tank order");
                check(event.impulse.dot(normals[wall]) > 0, "wall impulse points inward");
                touched = true;
            }
        }
        check(touched, "each of the five solid walls produces contact");
        check(world.snapshot()[1].linear_velocity.dot(normals[wall]) > -0.01,
              "inelastic contact removes inward motion");
    }
}

/** Rotational CFL must use radius about COM, not radius about a box center. */
void mesh_motion_bound() {
    auto c = scene();
    c.adaptive = true;
    c.duration = 1;
    c.max_dt = 0.1;
    auto body = initial_body(c.objects[0], c);
    body.radius = 0.2;
    body.size = Vec3::Constant(0.1);
    body.angular_velocity = Vec3::UnitZ();
    const Particles<3> no_fluid;
    const double dt = choose_timestep(c, no_fluid, 0, 0.1, 1, {body});
    near(dt, c.cfl * c.spacing / body.radius, 1e-14, "mesh COM radius bounds rotating surface");
}

/** The fluid and body exchange opposite impulses with no external force/contact.
 * Independently recompute final fluid fields to catch stale boundary state.
 */
void coupled_motion(bool divergence) {
    auto c = scene();
    c.divergence_correction = divergence;
    Simulation<3> sim(c);
    for (std::size_t i = 0; i < sim.particles().position.size(); ++i)
        sim.particles().velocity[i] =
            Vec3(.04, -.02, .01) - 0.4 * (sim.particles().position[i] - Vec3(.21, .2, .19));
    const auto momentum = [&]() -> Vec3 {
        Vec3 sum = sim.rigid_bodies()[1].mass * sim.rigid_bodies()[1].linear_velocity;
        for (const auto &v : sim.particles().velocity)
            sum += c.mass() * v;
        return sum;
    };
    const Vec3 initial_momentum = momentum();
    const auto angular_momentum = [&]() -> Vec3 {
        const auto &body = sim.rigid_bodies()[1];
        const Eigen::Matrix3d r = body.orientation.toRotationMatrix();
        Vec3 sum = body.position.cross(body.mass * body.linear_velocity) +
                   r * body.inertia * r.transpose() * body.angular_velocity;
        for (std::size_t i = 0; i < sim.particles().position.size(); ++i)
            sum += sim.particles().position[i].cross(c.mass() * sim.particles().velocity[i]);
        return sum;
    };
    const Vec3 initial_angular = angular_momentum();
    std::size_t applied = 0;
    while (!sim.finished()) {
        sim.step();
        applied += sim.stats().density_pressure.bodies[1].total().applied_pairs +
                   sim.stats().divergence_pressure.bodies[1].total().applied_pairs;
        near((momentum() - initial_momentum).norm(), 0, 1e-10, "coupled linear momentum");
        // Spatial orientation/gyroscopic integration introduces timestep error;
        // pressure impulses themselves must still transfer all three torques.
        near((angular_momentum() - initial_angular).norm(), 0, 1e-7, "coupled angular momentum");
    }
    check(applied > 0, "wet object receives fluid reactions");
    check(sim.rigid_bodies()[1].linear_velocity.norm() > 1e-5, "water changes object velocity");

    // Final normalization, positions and relative velocities must all describe
    // the body AFTER Bullet, in both full DFSPH and density-only mode.
    CubicSpline<3> kernel(c.support_radius);
    const auto &fluid = sim.particles();
    for (std::size_t i = 0; i < fluid.position.size(); ++i) {
        double density = 0, rate = 0;
        for (std::size_t j = 0; j < fluid.position.size(); ++j) {
            const Vec3 d = fluid.position[i] - fluid.position[j];
            density += c.particle_volume() * kernel.value(d.norm());
            rate += c.particle_volume() *
                    (fluid.velocity[i] - fluid.velocity[j]).dot(kernel.gradient(d));
        }
        for (std::size_t b = 0; b < sim.boundaries().position.size(); ++b) {
            const Vec3 d = fluid.position[i] - sim.boundaries().position[b];
            density += sim.boundaries().volume[b] * kernel.value(d.norm());
            rate += sim.boundaries().volume[b] *
                    (fluid.velocity[i] - sim.boundaries().velocity[b]).dot(kernel.gradient(d));
        }
        near(fluid.density_ratio[i], density, 1e-11, "fresh final density with moving mesh");
        near(fluid.density_rate[i], rate, 1e-10, "fresh final boundary-relative rate");
    }
}
} // namespace

int main() {
    try {
        inertia_and_impulses();
        dry_motion();
        prescribed_motion();
        wall_contacts();
        mesh_motion_bound();
        coupled_motion(true);
        coupled_motion(false);
        std::cout << "Spatial rigid-body dynamics and coupling passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
