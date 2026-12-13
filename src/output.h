#pragma once
#include "simulation.h"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iosfwd>

namespace apple {

/** Output in D dimensions. Vector quantities get one CSV column per axis (suffix _x, _y
 * and in 3D _z); 2D files are unchanged. Body poses and angular quantities go through
 * dimension-specific helpers in output.cpp (angles in 2D, quaternions in 3D).
 */

/**
 * @brief Aggregate the current particle state and step statistics into CSV-compatible scalars.
 * Energy is for the configured slice (2D); relative density errors are fractions. Empty bulk
 * statistics are null. Throws on non-finite diagnostic state.
 */
template <int D> Json diagnostics(const Simulation<D> &sim, double initial_energy);

/**
 * @brief Format finish() output for the terminal without changing the caller's stream settings.
 */
void print_run_summary(std::ostream &out, const Json &summary);

/**
 * @brief Viewer snapshot with positions, velocities, and per-particle display fields.
 */
template <int D> struct Frame {
    std::vector<std::size_t> id; // Permanent IDs; gaps are legal after removal.
    Positions<D> position, velocity;
    std::vector<double> density_error, divergence, speed, neighbors;
    double time = 0.0;
    std::vector<RigidBody<D>> bodies; // Optional for historical fluid-only recordings.
    std::vector<RigidContactEvent<D>> contacts; // Absolute event times for display/replay.
};

/**
 * @brief Copy current simulation fields into a viewer snapshot.
 */
template <int D> Frame<D> current_frame(const Simulation<D> &sim);

/**
 * @brief Read a recorded particle CSV, checking row layout and increasing permanent IDs.
 * The timestamp is supplied by the separate frame index. D cannot be deduced from the
 * arguments, so call it as read_frame<2>(path, time).
 */
template <int D> Frame<D> read_frame(const std::filesystem::path &path, double time);

/**
 * @brief Save one experiment and accumulate its end-of-run diagnostics.
 * Owns a new output directory; never overwrites an existing run. record() is intended
 * to be called once initially and once per completed timestep.
 */
template <int D> class Recorder {
  public:
    /**
     * @brief Create streams and write the resolved config, build metadata, and running status.
     */
    Recorder(const std::filesystem::path &directory, const Simulation<D> &sim);

    /**
     * @brief Append one diagnostic sample, update aggregates, and save a frame if due.
     */
    void record(const Simulation<D> &sim);

    /**
     * @brief Write and return the final summary, retaining numerical failure flags.
     * If a step failed, energy and divergence use the last successfully recorded sample.
     */
    Json finish(const Simulation<D> &sim, const std::string &error = "");

  private:
    // Output ownership and the last successfully recorded energy reference.
    std::filesystem::path directory_;
    std::ofstream diagnostics_, frames_, pressure_reactions_, rigid_contacts_, removals_;
    std::vector<RigidContactEvent<D>> pending_contacts_; // Since previous saved frame.
    double initial_energy_, last_energy_ = initial_energy_;
    Json last_divergence_rms_ = 0.0, last_removal_diagnostics_ = Json::object();
    double initial_coupled_energy_ = 0.0, last_coupled_energy_ = 0.0;
    bool has_coupled_energy_ = false;
    double next_frame_ = 0.0;

    // Failure counts, extrema, and step-only aggregates for summary.json.
    std::size_t frame_count_ = 0, density_failures_ = 0, divergence_failures_ = 0,
                wall_failures_ = 0;
    double max_wall_penetration_ = 0.0;
    double peak_compression_mean_ = 0.0, peak_compression_max_ = 0.0;
    double peak_divergence_rms_ = 0.0, max_courant_number_ = 0.0;
    double min_dt_ = 0.0, max_dt_ = 0.0;
    double density_iteration_sum_ = 0.0, divergence_iteration_sum_ = 0.0;
    int max_density_iterations_ = 0, max_divergence_iterations_ = 0;
    std::size_t recorded_steps_ = 0;
    std::size_t rigid_contact_count_ = 0, rigid_contact_failures_ = 0, fluid_entries_ = 0,
                peak_inside_ = 0;
    double max_rigid_penetration_ = 0.0, max_object_penetration_ = 0.0, rigid_contact_work_ = 0.0;
    std::chrono::steady_clock::time_point start_ = std::chrono::steady_clock::now();
    bool header_written_ = false;

    /**
     * @brief Write one particle CSV and append its physical timestamp to the frame index.
     */
    void frame(const Simulation<D> &sim);
};
} // namespace apple
