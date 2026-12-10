#include "output.h"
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
void near(double actual, double expected, const char *message) {
    check(std::abs(actual-expected) < 1e-12, message);
}
Config<2> scene() {
    Config<2> c;
    c.spacing = c.boundary_spacing = 0.025;
    c.support_radius = 0.1;
    c.block = {{0.45, 0.45}, {0.5, 0.5}};
    c.gravity.setZero();
    c.duration = c.initial_dt = 0.001;
    c.divergence_tolerance = 1e-8;
    c.divergence_correction = false;
    return c;
}

void config_test() {
    auto j = scene().json();
    check(!Config<2>::parse(j).divergence_correction, "disabled setting round trips");
    j["solver"].erase("divergence_correction");
    check(Config<2>::parse(j).divergence_correction, "missing flag preserves full DFSPH");
    j["solver"]["divergence_correction"] = 0;
    bool rejected = false;
    try {
        Config<2>::parse(j);
    } catch (const std::exception &) {
        rejected = true;
    }
    check(rejected, "flag must be a JSON boolean, not an integer");
}

void correction_and_measurement_test() {
    auto off_config = scene();
    auto on_config = off_config;
    on_config.divergence_correction = true;
    Simulation<2> off(off_config), on(on_config);
    for (auto *sim : {&off, &on}) {
        // An underdense four-particle patch approaches itself. Density prediction
        // stays below rest density, so only the divergence stage has work to do.
        for (std::size_t i = 0; i < sim->particles().position.size(); ++i)
            sim->particles().velocity[i] = -2*(sim->particles().position[i]-Vec2(0.475, 0.475));
        sim->refresh_geometry();
        for (std::size_t i = 0; i < sim->particles().position.size(); ++i)
            check(sim->particles().density_ratio[i] + off_config.initial_dt*sim->particles().density_rate[i] < 1,
                  "fixture does not need density pressure");
    }
    const auto before = off.particles();
    off.step();
    on.step();
    double correction = 0, measured_divergence = 0;
    for (std::size_t i = 0; i < before.velocity.size(); ++i) {
        near((off.particles().velocity[i]-before.velocity[i]).norm(), 0, "off mode skips pressure update");
        near((off.particles().position[i]-before.position[i]-off_config.initial_dt*before.velocity[i]).norm(),
             0, "density and advection stages remain present");
        correction += (on.particles().velocity[i]-off.particles().velocity[i]).squaredNorm();
        measured_divergence = std::max(measured_divergence, std::abs(off.particles().divergence[i]));
    }
    check(correction > 1e-8 && measured_divergence > 0.01, "switch changes correction, not measurement");
    check(off.stats().divergence.iterations == 0 && on.stats().divergence.iterations > 0,
          "only enabled mode executes divergence iterations");
    const auto d = diagnostics(off, 0);
    check(d["divergence_converged"].is_null() && d["divergence_pressure_residual"].is_null(),
          "disabled convergence and residual are not applicable");
    near(d["divergence_projection_delta_ke"].get<double>(), 0, "no hidden divergence pressure work");
}

void retained_contact_test() {
    auto c = scene();
    c.block.max = {0.475, 0.475}; // One particle; no fluid-fluid pressure interaction.
    Simulation<2> sim(c);
    sim.particles().position[0] = {0.5, 0.001};
    sim.particles().velocity[0] = {0, -1};
    sim.refresh_geometry();
    check(sim.particles().density_ratio[0] + c.initial_dt*sim.particles().density_rate[0] < 1,
          "contact fixture does not need density pressure");
    const double initial_energy = sim.kinetic_energy();

    // The density-stage swept constraint allows arrival exactly at the wall.
    // Post-advection contact must then remove the remaining inward velocity even
    // though the divergence solver (which normally does that) is not called.
    sim.step();
    near(sim.particles().position[0].y(), 0, "particle arrives at wall without clipping");
    near(sim.particles().velocity[0].y(), 0, "standalone contact removes inward velocity");
    near(sim.particles().density_rate[0], 0, "rates refreshed after standalone contact");
    check(sim.stats().wall_contacts > 0, "contact application recorded");
    near(sim.stats().post_advection_contact_kinetic_change, -initial_energy, "standalone contact work");
    near(sim.stats().density.kinetic_change, 0, "no density work in isolated contact fixture");
    near(sim.stats().divergence.kinetic_change, 0, "contact not mislabeled as divergence pressure");
    const auto d = diagnostics(sim, initial_energy);
    near(d["contact_delta_ke"].get<double>(), d["density_contact_delta_ke"].get<double>() +
         d["divergence_contact_delta_ke"].get<double>() + d["post_advection_contact_delta_ke"].get<double>(),
         "contact split closes without double counting");
    near(d["energy_change"].get<double>(), d["contact_delta_ke"].get<double>(), "isolated energy budget closes");
}
} // namespace

int main() {
    try {
        config_test();
        correction_and_measurement_test();
        retained_contact_test();
        std::cout << "Divergence switch, live measurements and retained post-advection contact passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
