// Exercise the dataset's complete 16,000-step clock with only eight stationary
// particles. The old constant scheduling tolerance shifted frames after 6.7 s.
#include "output.h"
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>

using namespace apple;

int main() {
    const auto directory = std::filesystem::temp_directory_path() /
        ("apple-cadence-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        Config<3> c;
        c.tank.min = Vec3::Zero();
        c.tank.max = Vec3::Constant(0.4);
        c.block.min = Vec3::Constant(0.1);
        c.block.max = Vec3::Constant(0.2);
        c.spacing = c.boundary_spacing = 0.05;
        c.support_radius = 0.1;
        c.gravity = Vec3::Zero();
        c.initial_dt = c.max_dt = 0.0005;
        c.adaptive = false;
        c.duration = 8.0;
        c.write_frames = true;
        c.frame_interval = 0.02;
        Simulation<3> sim(c);
        Recorder<3> recorder(directory, sim);
        recorder.record(sim);
        while (!sim.finished()) {
            sim.step();
            recorder.record(sim);
        }
        if (recorder.finish(sim).at("status") != "completed")
            throw std::runtime_error("Cadence fixture failed to complete");
        std::ifstream index(directory / "frames.csv");
        std::string row;
        std::getline(index, row); // Header.
        int count = 0;
        while (std::getline(index, row)) {
            const double time = std::stod(row.substr(0, row.find(',')));
            if (std::abs(time - count * c.frame_interval) > 1e-8)
                throw std::runtime_error("Saved frame shifted off the requested cadence");
            ++count;
        }
        if (count != 401)
            throw std::runtime_error("Expected exactly 401 frames");
        std::filesystem::remove_all(directory);
        std::cout << "All 401 actual timestamps match the fixed cadence\n";
        return 0;
    } catch (const std::exception &e) {
        std::filesystem::remove_all(directory);
        std::cerr << e.what() << '\n';
        return 1;
    }
}
