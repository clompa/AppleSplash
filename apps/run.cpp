#include "output.h"
#include <iostream>
#include <memory>

int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "Usage: dam_break CONFIG.json NEW_OUTPUT_DIRECTORY\n";
        return 2;
    }
    std::unique_ptr<apple::Simulation> sim;
    std::unique_ptr<apple::Recorder> recorder;
    try {
        sim = std::make_unique<apple::Simulation>(apple::Config::load(argv[1]));
        recorder = std::make_unique<apple::Recorder>(argv[2], *sim);
        recorder->record(*sim);
        std::size_t failures = 0;
        while (!sim->finished()) {
            sim->step();
            recorder->record(*sim);
            const auto d = apple::diagnostics(*sim, 0.0);
            if (!sim->stats().density.converged || !sim->stats().divergence.converged ||
                d.at("wall_penetration_max").get<double>() > 1e-8 * sim->config().spacing)
                ++failures;
            if (sim->step_count() % 100 == 0)
                std::cout << "step=" << sim->step_count() << " t=" << sim->time()
                          << " dt=" << sim->stats().dt
                          << " iterations=" << sim->stats().density.iterations << '/'
                          << sim->stats().divergence.iterations << '\n';
        }
        recorder->finish(*sim);
        std::cout << "Recorded " << argv[2] << "; steps with numerical failures=" << failures
                  << '\n';
        return failures ? 1 : 0;
    } catch (const std::exception &e) {
        if (recorder && sim)
            recorder->finish(*sim, e.what());
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
