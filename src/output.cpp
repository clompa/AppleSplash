#include "output.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace apple {

/**
 * @brief Collect physical-field statistics without altering the simulation.
 */
Json diagnostics(const Simulation &sim, double initial_energy) {
    const auto &particles = sim.particles();
    const auto &config = sim.config();
    const std::size_t particle_count = particles.position.size();
    double min_density = std::numeric_limits<double>::infinity(), max_density = 0.0;
    double sum_density = 0.0, sum_error = 0.0, squared_error = 0.0, sum_compression = 0.0,
           max_compression = 0.0;
    double div_sum = 0.0, div_squared = 0.0, div_max = 0.0, rate_sum = 0.0, rate_max = 0.0;
    double bulk_error = 0.0, bulk_squared = 0.0, bulk_div_squared = 0.0;
    double speed_max = 0.0, outside_mass = 0.0, max_error = 0.0;
    std::size_t bulk_count = 0, excluded = 0;
    Vec2 center = Vec2::Zero(), momentum = Vec2::Zero();

    // Accumulate all-particle errors and a separate support-based bulk subset.
    for (std::size_t i = 0; i < particle_count; ++i) {
        const double density = config.rest_density * particles.density_ratio[i],
                     error = particles.density_ratio[i] - 1.0;
        min_density = std::min(min_density, density);
        max_density = std::max(max_density, density);
        sum_density += density;
        max_error = std::max(max_error, std::abs(error));
        sum_error += std::abs(error);
        squared_error += error * error;
        sum_compression += std::max(error, 0.0);
        max_compression = std::max(max_compression, error);

        // Keep raw signed divergence distinct from compression-only density change.
        const double divergence = particles.divergence[i];
        div_sum += divergence;
        div_squared += divergence * divergence;
        div_max = std::max(div_max, std::abs(divergence));
        const double compression_rate = std::max(particles.density_rate[i], 0.0);
        rate_sum += compression_rate;
        rate_max = std::max(rate_max, compression_rate);

        // Bulk classification is a support heuristic, not an exact free-surface detector.
        if (particles.density_ratio[i] >= config.bulk_support_threshold) {
            ++bulk_count;
            bulk_error += std::abs(error);
            bulk_squared += error * error;
            bulk_div_squared += divergence * divergence;
        }
        // Legacy CSV field remains zero: no particle is excluded by neighbor count.

        // Track global motion and escaped fluid without deleting particles.
        center += particles.position[i];
        momentum += config.mass() * particles.velocity[i];
        speed_max = std::max(speed_max, particles.velocity[i].norm());
        if (!config.tank.contains(particles.position[i]))
            outside_mass += config.mass();
    }

    // Combine spatial statistics with the solver and contact measurements.
    center /= static_cast<double>(particle_count);
    const double kinetic = sim.kinetic_energy(), potential = sim.potential_energy();
    const auto &step_stats = sim.stats();

    // A skipped solver has no convergence residual; raw particle divergence above
    // is still measured. CSV nulls become blank cells, not invented zero residuals.
    auto divergence_solver_value = [&](double value) -> Json {
        return config.divergence_correction ? Json(value) : Json(nullptr);
    };
    // These keys define the diagnostic CSV schema; null denotes unavailable data.
    Json values = {
        {"step", sim.step_count()},
        {"time", sim.time()},
        {"dt", step_stats.dt},
        {"step_wall_seconds", step_stats.wall_seconds},
        {"particle_count", particle_count},
        {"mass", particle_count * config.mass()},
        {"mass_outside_tank", outside_mass},
        {"kinetic_energy", kinetic},
        {"potential_energy", potential},
        {"total_energy", kinetic + potential},
        {"energy_change", kinetic + potential - initial_energy},
        {"density_min", min_density},
        {"density_mean", sum_density / particle_count},
        {"density_max", max_density},
        {"density_abs_error_mean", sum_error / particle_count},
        {"density_abs_error_max", max_error},
        {"density_signed_error_mean", sum_density / (particle_count * config.rest_density) - 1.0},
        {"density_error_rms", std::sqrt(squared_error / particle_count)},
        {"compression_mean", sum_compression / particle_count},
        {"compression_max", max_compression},
        {"bulk_count", bulk_count},
        {"bulk_density_abs_error_mean", bulk_count ? Json(bulk_error / bulk_count) : Json(nullptr)},
        {"bulk_density_error_rms",
         bulk_count ? Json(std::sqrt(bulk_squared / bulk_count)) : Json(nullptr)},
        {"bulk_divergence_rms",
         bulk_count ? Json(std::sqrt(bulk_div_squared / bulk_count)) : Json(nullptr)},
        {"divergence_mean", div_sum / particle_count},
        {"divergence_rms", std::sqrt(div_squared / particle_count)},
        {"divergence_abs_max", div_max},
        {"compression_rate_mean", rate_sum / particle_count},
        {"compression_rate_max", rate_max},
        {"dt_compression_rate_mean", step_stats.dt * rate_sum / particle_count},
        {"dt_compression_rate_max", step_stats.dt * rate_max},
        {"divergence_excluded_particles", excluded},
        {"density_iterations", step_stats.density.iterations},
        {"divergence_iterations", step_stats.divergence.iterations},
        {"divergence_correction", config.divergence_correction ? 1 : 0},
        {"density_initial_residual", step_stats.density.initial_mean},
        {"density_after_warm_residual", step_stats.density.after_warm_mean},
        {"density_final_residual", step_stats.density.final_mean},
        {"density_pressure_residual", step_stats.density.final_pressure_mean},
        {"density_max_residual", step_stats.density.final_max},
        {"divergence_initial_residual", divergence_solver_value(step_stats.divergence.initial_mean)},
        {"divergence_after_warm_residual", divergence_solver_value(step_stats.divergence.after_warm_mean)},
        {"divergence_final_residual", divergence_solver_value(step_stats.divergence.final_mean)},
        {"divergence_pressure_residual", divergence_solver_value(step_stats.divergence.final_pressure_mean)},
        {"divergence_max_residual", divergence_solver_value(step_stats.divergence.final_max)},
        {"density_converged", step_stats.density.converged ? 1 : 0},
        {"divergence_converged", config.divergence_correction ?
            Json(step_stats.divergence.converged ? 1 : 0) : Json(nullptr)},
        {"density_projection_delta_ke", step_stats.density.kinetic_change},
        {"density_contact_delta_ke", step_stats.density.contact_kinetic_change},
        {"divergence_contact_delta_ke", step_stats.divergence.contact_kinetic_change},
        {"divergence_projection_delta_ke", step_stats.divergence.kinetic_change},
        {"post_advection_contact_delta_ke", step_stats.post_advection_contact_kinetic_change},
        {"speed_max", speed_max},
        {"courant_number", step_stats.dt * speed_max / config.spacing},
        {"center_x", center.x()},
        {"center_y", center.y()},
        {"momentum_x", momentum.x()},
        {"momentum_y", momentum.y()},
        {"wall_penetration_max", step_stats.wall_crossing_depth},
        {"wall_correction_count", 0},
        {"wall_contact_projections", step_stats.wall_contacts},
        {"contact_delta_ke", step_stats.contact_kinetic_change},
        {"contact_impulse_x", step_stats.contact_impulse.x()},
        {"contact_impulse_y", step_stats.contact_impulse.y()}};

    // Refuse invalid physical measurements rather than writing misleading CSV values.
    if (!std::isfinite(kinetic + potential + sum_density + div_squared))
        throw std::runtime_error("Non-finite diagnostic");
    return values;
}

/**
 * @brief Adapt simulation arrays to the fields exposed by the point-cloud viewer.
 */
Frame current_frame(const Simulation &sim) {
    Frame frame;
    const auto &particles = sim.particles();
    frame.position = particles.position;
    frame.velocity = particles.velocity;
    frame.time = sim.time();
    frame.divergence = particles.divergence;
    for (std::size_t i = 0; i < particles.position.size(); ++i) {
        frame.density_error.push_back(particles.density_ratio[i] - 1.0);
        frame.speed.push_back(particles.velocity[i].norm());
        frame.neighbors.push_back(sim.fluid_neighbors()[i].size() - 1);
    }
    return frame;
}

/**
 * @brief Load recorded point data while preserving stable particle order.
 */
Frame read_frame(const std::filesystem::path &path, double time) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot open frame: " + path.string());
    Frame frame;
    frame.time = time;
    std::string line;
    std::getline(in, line);

    // Decode rows in the order written by Recorder::frame and verify stable IDs.
    while (std::getline(in, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        std::size_t id;
        double x, y, vx, vy, density, error, divergence, support, neighbors, boundaries;
        if (!(row >> id >> x >> y >> vx >> vy >> density >> error >> divergence >> support >>
              neighbors >> boundaries) ||
            id != frame.position.size())
            throw std::runtime_error("Malformed frame row");
        frame.position.emplace_back(x, y);
        frame.velocity.emplace_back(vx, vy);
        frame.density_error.push_back(error);
        frame.divergence.push_back(divergence);
        frame.speed.push_back(std::hypot(vx, vy));
        frame.neighbors.push_back(neighbors);
    }
    if (frame.position.empty())
        throw std::runtime_error("Empty frame");
    return frame;
}

/**
 * @brief Initialize a new experiment directory and its reproducibility records.
 */
Recorder::Recorder(const std::filesystem::path &directory, const Simulation &sim)
    : directory_(directory), initial_energy_(sim.kinetic_energy() + sim.potential_energy()) {
    // A trailing separator gives path::parent_path() the run directory itself.
    // Strip separators before creating parents, preserving root paths and symlinks.
    while (directory_.has_relative_path() && directory_.filename().empty())
        directory_ = directory_.parent_path();
    if (!directory_.parent_path().empty())
        std::filesystem::create_directories(directory_.parent_path());
    if (!std::filesystem::create_directory(directory_))
        throw std::runtime_error("Run directory already exists; refusing to overwrite: " +
                                 directory_.string());

    // Create the output streams only after acquiring a new run directory.
    std::filesystem::create_directory(directory_ / "frames");
    diagnostics_.exceptions(std::ios::failbit | std::ios::badbit);
    frames_.exceptions(std::ios::failbit | std::ios::badbit);
    diagnostics_.open(directory_ / "diagnostics.csv");
    frames_.open(directory_ / "frames.csv");
    diagnostics_ << std::setprecision(17);
    frames_ << std::setprecision(17) << "time,file\n";

    // Preserve resolved parameters and build provenance alongside the trajectory.
    std::ofstream(directory_ / "config.json") << sim.config().json().dump(2) << '\n';
    Json metadata = {{"source_commit_at_configure", APPLE_REV},
                     {"compiler", APPLE_COMPILER},
                     {"build_type", APPLE_BUILD_TYPE},
                     {"particle_count", sim.particles().position.size()},
                     {"particle_mass", sim.config().mass()},
                     {"represented_area", sim.config().area() * sim.particles().position.size()},
                     {"smoothing_length", sim.config().support_radius / 2.0},
                     {"units", "SI, 2D slice with configured depth; density is volumetric"},
                     {"viscosity", 0.0},
                     {"boundary_model", "akinci2012_static"},
                     {"boundary_target_spacing", sim.config().boundary_spacing},
                     {"boundary_inward_offset", sim.config().boundary_offset()}};
    std::ofstream(directory_ / "metadata.json") << metadata.dump(2) << '\n';
    // An interrupted process leaves an honest status, not a stale success record.
    std::ofstream(directory_ / "summary.json") << Json({{"status", "running"}}).dump(2) << '\n';
}

/**
 * @brief Save particle fields at full precision and register the frame timestamp.
 */
void Recorder::frame(const Simulation &sim) {
    std::ostringstream name;
    name << "frames/frame_" << std::setw(6) << std::setfill('0') << frame_count_++ << ".csv";
    std::ofstream out(directory_ / name.str());
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(17)
        << "id,x,y,vx,vy,density,density_error,divergence,support,fluid_neighbors,boundary_"
           "neighbors\n";

    // Each row is a stable particle ID with physical and neighborhood fields.
    const auto &p = sim.particles();
    for (std::size_t i = 0; i < p.position.size(); ++i)
        out << i << ',' << p.position[i].x() << ',' << p.position[i].y() << ',' << p.velocity[i].x()
            << ',' << p.velocity[i].y() << ',' << sim.config().rest_density * p.density_ratio[i]
            << ',' << p.density_ratio[i] - 1.0 << ',' << p.divergence[i] << ','
            << p.density_ratio[i] << ',' << sim.fluid_neighbors()[i].size() - 1 << ','
            << sim.boundary_neighbors()[i].size() << '\n';

    // Index by actual simulation time, which may differ from the requested frame cadence.
    frames_ << sim.time() << ',' << name.str() << '\n';
    frames_.flush();
}

/**
 * @brief Append a complete diagnostic row and update run-wide extrema and failure counts.
 */
void Recorder::record(const Simulation &sim) {
    const auto j = diagnostics(sim, initial_energy_);

    // Derive the header and row from the same ordered keys to keep columns aligned.
    if (!header_written_) {
        bool first = true;
        for (const auto &item : j.items()) {
            if (!first)
                diagnostics_ << ',';
            diagnostics_ << item.key();
            first = false;
        }
        diagnostics_ << '\n';
        header_written_ = true;
    }

    // Empty bulk statistics become blank CSV fields, not fabricated zeros.
    bool first = true;
    for (const auto &value : j) {
        if (!first)
            diagnostics_ << ',';
        if (!value.is_null())
            diagnostics_ << value.dump();
        first = false;
    }
    diagnostics_ << '\n';
    diagnostics_.flush();

    // Cache the last valid sample and field extrema, including the initial state.
    last_energy_ = j.at("total_energy").get<double>();
    last_divergence_rms_ = j.at("divergence_rms").get<double>();
    peak_compression_mean_ =
        std::max(peak_compression_mean_, j.at("compression_mean").get<double>());
    peak_compression_max_ = std::max(peak_compression_max_, j.at("compression_max").get<double>());
    peak_divergence_rms_ = std::max(peak_divergence_rms_, j.at("divergence_rms").get<double>());
    max_courant_number_ = std::max(max_courant_number_, j.at("courant_number").get<double>());
    // The initial CSV row has dt=0 and no solver iterations; exclude it from step statistics.
    if (sim.step_count() > 0) {
        const auto &s = sim.stats();
        min_dt_ = recorded_steps_ == 0 ? s.dt : std::min(min_dt_, s.dt);
        max_dt_ = std::max(max_dt_, s.dt);
        density_iteration_sum_ += s.density.iterations;
        divergence_iteration_sum_ += s.divergence.iterations;
        max_density_iterations_ = std::max(max_density_iterations_, s.density.iterations);
        max_divergence_iterations_ = std::max(max_divergence_iterations_, s.divergence.iterations);
        ++recorded_steps_;
    }

    // Preserve failures even if later timesteps converge again.
    if (!sim.stats().density.converged)
        ++density_failures_;
    if (sim.config().divergence_correction && !sim.stats().divergence.converged)
        ++divergence_failures_;
    const double penetration = j.at("wall_penetration_max").get<double>();
    max_wall_penetration_ = std::max(max_wall_penetration_, penetration);
    if (penetration > 1e-8 * sim.config().spacing)
        ++wall_failures_;

    // Save at most one frame per step and always include the final state when enabled.
    if (sim.config().write_frames && (sim.time() + 1e-12 >= next_frame_ || sim.finished())) {
        frame(sim);
        next_frame_ = (std::floor((sim.time() + 1e-12) / sim.config().frame_interval) + 1.0) *
                      sim.config().frame_interval;
    }
}

/**
 * @brief Persist a final status and aggregate metrics from recorded samples.
 */
Json Recorder::finish(const Simulation &sim, const std::string &error) {
    // A failed step may leave non-finite particle state; summarize the last CSV sample.
    const double final_energy = last_energy_;
    const double energy_change = final_energy - initial_energy_;
    // Relative change is meaningless when the initial total energy is near zero.
    const bool has_energy_reference = std::abs(initial_energy_) > 1e-12;
    const double wall_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
    const bool valid = error.empty() && sim.finished() && density_failures_ == 0 &&
                       divergence_failures_ == 0 && wall_failures_ == 0;

    // Keep the summary schema shared by the terminal and the experiment record.
    Json j = {{"status", !error.empty() ? "failed"
                         : valid        ? "completed"
                                        : "numerical_failure"},
              {"error", error},
              {"time", sim.time()},
              {"steps", sim.step_count()},
              {"density_nonconverged_steps", density_failures_},
              {"divergence_nonconverged_steps", divergence_failures_},
              {"divergence_correction", sim.config().divergence_correction},
              {"wall_penetration_steps", wall_failures_},
              {"max_wall_penetration", max_wall_penetration_},
              {"wall_corrections", 0},
              {"initial_energy", initial_energy_},
              {"final_energy", final_energy},
              {"final_energy_change", energy_change},
              {"final_energy_change_percent",
               has_energy_reference ? Json(100.0 * energy_change / std::abs(initial_energy_))
                                    : Json(nullptr)},
              {"particle_count", sim.particles().position.size()},
              {"wall_seconds", wall_seconds},
              {"peak_compression_mean", peak_compression_mean_},
              {"peak_compression_max", peak_compression_max_},
              {"final_divergence_rms", last_divergence_rms_},
              {"peak_divergence_rms", peak_divergence_rms_},
              {"max_courant_number", max_courant_number_},
              {"recorded_steps", recorded_steps_},
              {"min_dt", recorded_steps_ ? Json(min_dt_) : Json(nullptr)},
              {"max_dt", recorded_steps_ ? Json(max_dt_) : Json(nullptr)},
              {"mean_density_iterations",
               recorded_steps_ ? density_iteration_sum_ / recorded_steps_ : 0.0},
              {"mean_divergence_iterations",
               recorded_steps_ ? divergence_iteration_sum_ / recorded_steps_ : 0.0},
              {"max_density_iterations", max_density_iterations_},
              {"max_divergence_iterations", max_divergence_iterations_}};

    // Replace the initial running status only when finalizing the experiment.
    std::ofstream out(directory_ / "summary.json");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << j.dump(2) << '\n';
    return j;
}

/**
 * @brief Render the same aggregate metrics stored in summary.json.
 */
void print_run_summary(std::ostream &out, const Json &summary) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(3);
    text << "\nExperiment summary: " << summary.at("status").get<std::string>() << '\n';
    if (!summary.value("divergence_correction", true))
        text << "  Divergence correction: disabled (density-only DFSPH; convergence n/a)\n";
    text << "  Simulated: " << summary.at("time").get<double>()
         << " s | steps: " << summary.at("steps")
         << " | particles: " << summary.at("particle_count")
         << " | wall time: " << summary.at("wall_seconds").get<double>() << " s\n";
    text << "  Energy change: ";
    if (summary.at("final_energy_change_percent").is_null())
        text << "n/a (initial energy approximately zero)";
    else
        text << std::showpos << summary.at("final_energy_change_percent").get<double>() << "%"
             << std::noshowpos;
    text << " (" << std::showpos << summary.at("final_energy_change").get<double>()
         << std::noshowpos << " J; initial: " << summary.at("initial_energy").get<double>()
         << " J)\n";
    text << std::setprecision(4) << "  Peak compression: mean "
         << 100.0 * summary.at("peak_compression_mean").get<double>() << "% | max "
         << 100.0 * summary.at("peak_compression_max").get<double>() << "%\n";
    text << "  Divergence RMS: final " << summary.at("final_divergence_rms").get<double>()
         << " | peak " << summary.at("peak_divergence_rms").get<double>() << " 1/s\n";
    text << "  Nonconverged steps: density " << summary.at("density_nonconverged_steps")
         << " | divergence " << summary.at("divergence_nonconverged_steps") << '\n';
    text << std::setprecision(1) << "  Iterations (mean / max): density "
         << summary.at("mean_density_iterations").get<double>() << " / "
         << summary.at("max_density_iterations") << " | divergence "
         << summary.at("mean_divergence_iterations").get<double>() << " / "
         << summary.at("max_divergence_iterations") << '\n';
    text << "  Timestep min / max: ";
    if (summary.at("min_dt").is_null())
        text << "n/a (no recorded steps)\n";
    else
        text << std::scientific << std::setprecision(3) << summary.at("min_dt").get<double>()
             << " / " << summary.at("max_dt").get<double>() << " s\n";
    text << std::defaultfloat << std::setprecision(4)
         << "  Max Courant number: " << summary.at("max_courant_number").get<double>() << '\n';
    text << "  Wall-crossing steps: " << summary.at("wall_penetration_steps")
         << " | max depth: " << summary.at("max_wall_penetration").get<double>() << " m\n";
    out << text.str();
}
} // namespace apple
