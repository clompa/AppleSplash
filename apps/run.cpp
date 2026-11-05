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
        while (!sim->finished()) {
            sim->step();
            recorder->record(*sim);
            if (sim->step_count() % 100 == 0)
                std::cout << "step=" << sim->step_count() << " t=" << sim->time()
                          << " dt=" << sim->stats().dt
                          << " iterations=" << sim->stats().density.iterations << '/'
                          << sim->stats().divergence.iterations << '\n';
        }
        const auto summary = recorder->finish(*sim);
        apple::print_run_summary(std::cout, summary);
        std::cout << "Recorded " << argv[2] << '\n';
        return summary.at("status") == "completed" ? 0 : 1;
    } catch (const std::exception &e) {
        if (recorder && sim) {
            const auto summary = recorder->finish(*sim, e.what());
            apple::print_run_summary(std::cout, summary);
        }
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
}
