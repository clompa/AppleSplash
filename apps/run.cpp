#include "output.h"
#include <iostream>
#include <memory>

namespace {
/**
 * @brief Run one configured headless experiment in dimension D; nonzero on recorded failure.
 */
template <int D> int run(const char *config_path, const char *output_path) {
    std::unique_ptr<apple::Simulation<D>> sim;
    std::unique_ptr<apple::Recorder<D>> recorder;
    try {
        // Load and initialize before creating the new output directory.
        sim = std::make_unique<apple::Simulation<D>>(apple::Config<D>::load(config_path));
        recorder = std::make_unique<apple::Recorder<D>>(output_path, *sim);
        recorder->record(*sim);

        // Advance physics independently of visualization, recording every completed step.
        while (!sim->finished()) {
            sim->step();
            recorder->record(*sim);
            if (sim->step_count() % 100 == 0)
                std::cout << "step=" << sim->step_count() << " t=" << sim->time()
                          << " dt=" << sim->stats().dt
                          << " iterations=" << sim->stats().density.iterations << '/'
                          << sim->stats().divergence.iterations << '\n';
        }

        // Persist and display the same final status and aggregate measurements.
        const auto summary = recorder->finish(*sim);
        apple::print_run_summary(std::cout, summary);
        std::cout << "Recorded " << output_path << '\n';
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
} // namespace

/**
 * @brief Read the config's "dimension" (default 2) and run the matching simulation.
 */
int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "Usage: dam_break CONFIG.json NEW_OUTPUT_DIRECTORY\n";
        return 2;
    }
    int dimension;
    try {
        dimension = apple::config_dimension(argv[1]);
    } catch (const std::exception &e) {
        std::cerr << "Error: " << e.what() << '\n';
        return 1;
    }
    switch (dimension) {
    case 2:
        return run<2>(argv[1], argv[2]);
    default:
        // Simulation<3> is not compiled yet: 3D scenes (tank sampling, bodies) come next.
        std::cerr << "Error: dimension " << dimension << " is not supported yet (only 2D)\n";
        return 1;
    }
}
