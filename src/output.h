#pragma once
#include "simulation.h"
#include <filesystem>
#include <fstream>

namespace apple {
Json diagnostics(const Simulation &sim, double initial_energy);
struct Frame {
    Positions position, velocity;
    std::vector<double> density_error, divergence, speed, neighbors;
    double time = 0.0;
};
Frame current_frame(const Simulation &sim);
Frame read_frame(const std::filesystem::path &path, double time);
class Recorder {
  public:
    Recorder(const std::filesystem::path &directory, const Simulation &sim);
    void record(const Simulation &sim);
    void finish(const Simulation &sim, const std::string &error = "");

  private:
    std::filesystem::path directory_;
    std::ofstream diagnostics_, frames_;
    double initial_energy_, next_frame_ = 0.0;
    std::size_t frame_count_ = 0, density_failures_ = 0, divergence_failures_ = 0,
                wall_failures_ = 0;
    double max_wall_penetration_ = 0.0;
    bool header_written_ = false;
    void frame(const Simulation &sim);
};
} // namespace apple
