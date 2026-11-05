#pragma once
#include "simulation.h"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iosfwd>

namespace apple {
Json diagnostics(const Simulation &sim, double initial_energy);
void print_run_summary(std::ostream &out, const Json &summary);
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
    Json finish(const Simulation &sim, const std::string &error = "");

  private:
    std::filesystem::path directory_;
    std::ofstream diagnostics_, frames_;
    double initial_energy_, last_energy_ = initial_energy_, last_divergence_rms_ = 0.0;
    double next_frame_ = 0.0;
    std::size_t frame_count_ = 0, density_failures_ = 0, divergence_failures_ = 0,
                wall_failures_ = 0;
    double max_wall_penetration_ = 0.0;
    double peak_compression_mean_ = 0.0, peak_compression_max_ = 0.0;
    double peak_divergence_rms_ = 0.0, max_courant_number_ = 0.0;
    double min_dt_ = 0.0, max_dt_ = 0.0;
    double density_iteration_sum_ = 0.0, divergence_iteration_sum_ = 0.0;
    int max_density_iterations_ = 0, max_divergence_iterations_ = 0;
    std::size_t recorded_steps_ = 0;
    std::chrono::steady_clock::time_point start_ = std::chrono::steady_clock::now();
    bool header_written_ = false;
    void frame(const Simulation &sim);
};
} // namespace apple
