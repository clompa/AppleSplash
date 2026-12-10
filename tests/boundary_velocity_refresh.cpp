#include "simulation.h"
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}

void compare_refresh(BodyShape shape) {
    Config<2> config;
    config.tank = {{0, 0}, {1, 1}};
    config.block = {{0.1, 0.1}, {0.5, 0.5}};
    ObjectConfig<2> object;
    object.id = "immersed";
    object.shape = shape;
    object.motion = BodyMotion::Dynamic;
    object.position = {0.3, 0.3};
    object.radius = 0.06;
    object.size = {0.12, 0.08};
    object.angle = 0.3;
    object.density = 600;
    config.objects.push_back(object);
    Simulation<2> simulation(config);
    auto boundary = simulation.boundaries();
    auto particles = simulation.particles();
    SphOperators<2> cached(config, boundary);
    cached.rebuild(particles, boundary);
    const auto density = particles.density_ratio;
    const auto diagonal = cached.inverse_diagonal();
    const auto fluid_neighbors = cached.fluid_neighbors();
    const auto boundary_neighbors = cached.boundary_neighbors();
    const auto stationary_rate = particles.density_rate;

    // Static -> translating/rotating -> static. In particular, the all-static
    // shortcut must be enabled again after a moving snapshot is replaced.
    for (bool moving : {true, false}) {
        for (std::size_t b = 0; b < boundary.velocity.size(); ++b) {
            boundary.velocity[b] = Vec2::Zero();
            if (moving && boundary.body_id[b] == 1) {
                const Vec2 lever = boundary.position[b] - object.position;
                boundary.velocity[b] = Vec2(0.04, -0.03) + 1.2*Vec2(-lever.y(), lever.x());
            }
        }
        auto refreshed = particles;
        auto rebuilt = particles;
        cached.refresh_boundary_velocities(boundary);
        check(refreshed.density_rate == stationary_rate, "refresh must not mutate particle rates");
        cached.update_rates(refreshed);
        SphOperators<2> reference(config, boundary);
        reference.rebuild(rebuilt, boundary);
        check(refreshed.density_rate == rebuilt.density_rate, "continuity differs from rebuild");
        check(refreshed.divergence == rebuilt.divergence, "divergence differs from rebuild");
        check(refreshed.density_ratio == density, "density changed during refresh");
        check(cached.inverse_diagonal() == diagonal, "diagonal changed during refresh");
        check(cached.fluid_neighbors() == fluid_neighbors, "fluid neighbors changed during refresh");
        check(cached.boundary_neighbors() == boundary_neighbors, "boundary neighbors changed during refresh");
        check(moving ? refreshed.density_rate != stationary_rate
                     : refreshed.density_rate == stationary_rate,
              "moving/static boundary branch not exercised");

        std::vector<double> coefficients(particles.position.size());
        for (std::size_t i = 0; i < coefficients.size(); ++i)
            coefficients[i] = (static_cast<int>(i % 7)-3)*1e-5;
        PressureReactions<2> cached_reactions, rebuilt_reactions;
        cached_reactions.reset(simulation.rigid_bodies());
        rebuilt_reactions.reset(simulation.rigid_bodies());
        cached.apply_pressure(refreshed, coefficients, &cached_reactions);
        reference.apply_pressure(rebuilt, coefficients, &rebuilt_reactions);
        check(refreshed.velocity == rebuilt.velocity, "pressure correction differs from rebuild");
        for (std::size_t id = 0; id < cached_reactions.bodies.size(); ++id) {
            const auto a = cached_reactions.bodies[id].total();
            const auto b = rebuilt_reactions.bodies[id].total();
            check(a.linear == b.linear && a.angular == b.angular && a.applied_pairs == b.applied_pairs,
                  "reaction accounting differs from rebuild");
        }
    }
}
} // namespace

int main() {
    compare_refresh(BodyShape::Circle);
    compare_refresh(BodyShape::Rectangle);
}
