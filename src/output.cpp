#include "output.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace apple {
Json diagnostics(const Simulation &sim, double initial_energy) {
    const auto &p = sim.particles();
    const auto &c = sim.config();
    const std::size_t n = p.position.size();
    double min_density = std::numeric_limits<double>::infinity(), max_density = 0.0;
    double sum_density = 0.0, sum_error = 0.0, squared_error = 0.0, sum_compression = 0.0,
           max_compression = 0.0;
    double div_sum = 0.0, div_squared = 0.0, div_max = 0.0, rate_sum = 0.0, rate_max = 0.0;
    double bulk_error = 0.0, bulk_squared = 0.0, bulk_div_squared = 0.0;
    double speed_max = 0.0, outside_mass = 0.0, max_error = 0.0;
    std::size_t bulk_count = 0, excluded = 0;
    Vec2 center = Vec2::Zero(), momentum = Vec2::Zero();
    for (std::size_t i = 0; i < n; ++i) {
        const double rho = c.rest_density * p.density_ratio[i], error = p.density_ratio[i] - 1.0;
        min_density = std::min(min_density, rho);
        max_density = std::max(max_density, rho);
        sum_density += rho;
        max_error = std::max(max_error, std::abs(error));
        sum_error += std::abs(error);
        squared_error += error * error;
        sum_compression += std::max(error, 0.0);
        max_compression = std::max(max_compression, error);
        const double div = p.divergence[i];
        div_sum += div;
        div_squared += div * div;
        div_max = std::max(div_max, std::abs(div));
        const double compression_rate = std::max(p.density_rate[i], 0.0);
        rate_sum += compression_rate;
        rate_max = std::max(rate_max, compression_rate);
        if (p.density_ratio[i] >= c.bulk_support_threshold) {
            ++bulk_count;
            bulk_error += std::abs(error);
            bulk_squared += error * error;
            bulk_div_squared += div * div;
        }
        if (static_cast<int>(sim.fluid_neighbors()[i].size()) - 1 < c.min_divergence_neighbors)
            ++excluded;
        center += p.position[i];
        momentum += c.mass() * p.velocity[i];
        speed_max = std::max(speed_max, p.velocity[i].norm());
        if (!c.tank.contains(p.position[i]))
            outside_mass += c.mass();
    }
    center /= static_cast<double>(n);
    const double kinetic = sim.kinetic_energy(), potential = sim.potential_energy();
    const auto &s = sim.stats();
    Json j = {
        {"step", sim.step_count()},
        {"time", sim.time()},
        {"dt", s.dt},
        {"step_wall_seconds", s.wall_seconds},
        {"particle_count", n},
        {"mass", n * c.mass()},
        {"mass_outside_tank", outside_mass},
        {"kinetic_energy", kinetic},
        {"potential_energy", potential},
        {"total_energy", kinetic + potential},
        {"energy_change", kinetic + potential - initial_energy},
        {"density_min", min_density},
        {"density_mean", sum_density / n},
        {"density_max", max_density},
        {"density_abs_error_mean", sum_error / n},
        {"density_abs_error_max", max_error},
        {"density_signed_error_mean", sum_density / (n * c.rest_density) - 1.0},
        {"density_error_rms", std::sqrt(squared_error / n)},
        {"compression_mean", sum_compression / n},
        {"compression_max", max_compression},
        {"bulk_count", bulk_count},
        {"bulk_density_abs_error_mean", bulk_count ? Json(bulk_error / bulk_count) : Json(nullptr)},
        {"bulk_density_error_rms",
         bulk_count ? Json(std::sqrt(bulk_squared / bulk_count)) : Json(nullptr)},
        {"bulk_divergence_rms",
         bulk_count ? Json(std::sqrt(bulk_div_squared / bulk_count)) : Json(nullptr)},
        {"divergence_mean", div_sum / n},
        {"divergence_rms", std::sqrt(div_squared / n)},
        {"divergence_abs_max", div_max},
        {"compression_rate_mean", rate_sum / n},
        {"compression_rate_max", rate_max},
        {"dt_compression_rate_mean", s.dt * rate_sum / n},
        {"dt_compression_rate_max", s.dt * rate_max},
        {"divergence_excluded_particles", excluded},
        {"density_iterations", s.density.iterations},
        {"divergence_iterations", s.divergence.iterations},
        {"density_initial_residual", s.density.initial_mean},
        {"density_final_residual", s.density.final_mean},
        {"density_max_residual", s.density.final_max},
        {"divergence_initial_residual", s.divergence.initial_mean},
        {"divergence_final_residual", s.divergence.final_mean},
        {"divergence_max_residual", s.divergence.final_max},
        {"density_converged", s.density.converged ? 1 : 0},
        {"divergence_converged", s.divergence.converged ? 1 : 0},
        {"density_projection_delta_ke", s.density.kinetic_change},
        {"divergence_projection_delta_ke", s.divergence.kinetic_change},
        {"speed_max", speed_max},
        {"courant_number", s.dt * speed_max / c.spacing},
        {"center_x", center.x()},
        {"center_y", center.y()},
        {"momentum_x", momentum.x()},
        {"momentum_y", momentum.y()},
        {"wall_penetration_max", s.wall_crossing_depth},
        {"wall_correction_count", 0},
        {"wall_contact_projections", s.wall_contacts},
        {"contact_delta_ke", s.contact_kinetic_change},
        {"contact_impulse_x", s.contact_impulse.x()},
        {"contact_impulse_y", s.contact_impulse.y()}};
    if (!std::isfinite(kinetic + potential + sum_density + div_squared))
        throw std::runtime_error("Non-finite diagnostic");
    return j;
}
Frame current_frame(const Simulation &sim) {
    Frame f;
    const auto &p = sim.particles();
    f.position = p.position;
    f.velocity = p.velocity;
    f.time = sim.time();
    f.divergence = p.divergence;
    for (std::size_t i = 0; i < p.position.size(); ++i) {
        f.density_error.push_back(p.density_ratio[i] - 1.0);
        f.speed.push_back(p.velocity[i].norm());
        f.neighbors.push_back(sim.fluid_neighbors()[i].size() - 1);
    }
    return f;
}
Frame read_frame(const std::filesystem::path &path, double time) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot open frame: " + path.string());
    Frame f;
    f.time = time;
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        std::size_t id;
        double x, y, vx, vy, rho, error, div, support, neighbors, boundaries;
        if (!(row >> id >> x >> y >> vx >> vy >> rho >> error >> div >> support >> neighbors >>
              boundaries) ||
            id != f.position.size())
            throw std::runtime_error("Malformed frame row");
        f.position.emplace_back(x, y);
        f.velocity.emplace_back(vx, vy);
        f.density_error.push_back(error);
        f.divergence.push_back(div);
        f.speed.push_back(std::hypot(vx, vy));
        f.neighbors.push_back(neighbors);
    }
    if (f.position.empty())
        throw std::runtime_error("Empty frame");
    return f;
}
Recorder::Recorder(const std::filesystem::path &directory, const Simulation &sim)
    : directory_(directory), initial_energy_(sim.kinetic_energy() + sim.potential_energy()) {
    if (!directory_.parent_path().empty())
        std::filesystem::create_directories(directory_.parent_path());
    if (!std::filesystem::create_directory(directory_))
        throw std::runtime_error("Run directory already exists; refusing to overwrite: " +
                                 directory_.string());
    std::filesystem::create_directory(directory_ / "frames");
    diagnostics_.exceptions(std::ios::failbit | std::ios::badbit);
    frames_.exceptions(std::ios::failbit | std::ios::badbit);
    diagnostics_.open(directory_ / "diagnostics.csv");
    frames_.open(directory_ / "frames.csv");
    diagnostics_ << std::setprecision(17);
    frames_ << std::setprecision(17) << "time,file\n";
    std::ofstream(directory_ / "config.json") << sim.config().json().dump(2) << '\n';
    Json metadata = {{"source_commit_at_configure", APPLE_REV},
                     {"compiler", APPLE_COMPILER},
                     {"build_type", APPLE_BUILD_TYPE},
                     {"particle_count", sim.particles().position.size()},
                     {"particle_mass", sim.config().mass()},
                     {"represented_area", sim.config().area() * sim.particles().position.size()},
                     {"smoothing_length", sim.config().support_radius / 2.0},
                     {"units", "SI, 2D slice with configured depth; density is volumetric"},
                     {"viscosity", 0.0}};
    std::ofstream(directory_ / "metadata.json") << metadata.dump(2) << '\n';
    // An interrupted process leaves an honest status, not a stale success record.
    std::ofstream(directory_ / "summary.json") << Json({{"status", "running"}}).dump(2) << '\n';
}
void Recorder::frame(const Simulation &sim) {
    std::ostringstream name;
    name << "frames/frame_" << std::setw(6) << std::setfill('0') << frame_count_++ << ".csv";
    std::ofstream out(directory_ / name.str());
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << std::setprecision(17)
        << "id,x,y,vx,vy,density,density_error,divergence,support,fluid_neighbors,boundary_"
           "neighbors\n";
    const auto &p = sim.particles();
    for (std::size_t i = 0; i < p.position.size(); ++i)
        out << i << ',' << p.position[i].x() << ',' << p.position[i].y() << ',' << p.velocity[i].x()
            << ',' << p.velocity[i].y() << ',' << sim.config().rest_density * p.density_ratio[i]
            << ',' << p.density_ratio[i] - 1.0 << ',' << p.divergence[i] << ','
            << p.density_ratio[i] << ',' << sim.fluid_neighbors()[i].size() - 1 << ','
            << sim.boundary_neighbors()[i].size() << '\n';
    frames_ << sim.time() << ',' << name.str() << '\n';
    frames_.flush();
}
void Recorder::record(const Simulation &sim) {
    const auto j = diagnostics(sim, initial_energy_);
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
    if (!sim.stats().density.converged)
        ++density_failures_;
    if (!sim.stats().divergence.converged)
        ++divergence_failures_;
    const double penetration = j.at("wall_penetration_max").get<double>();
    max_wall_penetration_ = std::max(max_wall_penetration_, penetration);
    if (penetration > 1e-8 * sim.config().spacing)
        ++wall_failures_;
    if (sim.config().write_frames && (sim.time() + 1e-12 >= next_frame_ || sim.finished())) {
        frame(sim);
        next_frame_ = (std::floor((sim.time() + 1e-12) / sim.config().frame_interval) + 1.0) *
                      sim.config().frame_interval;
    }
}
void Recorder::finish(const Simulation &sim, const std::string &error) {
    const bool valid = error.empty() && sim.finished() && density_failures_ == 0 &&
                       divergence_failures_ == 0 && wall_failures_ == 0;
    Json j = {
        {"status", !error.empty() ? "failed"
                   : valid        ? "completed"
                                  : "numerical_failure"},
        {"error", error},
        {"time", sim.time()},
        {"steps", sim.step_count()},
        {"density_nonconverged_steps", density_failures_},
        {"divergence_nonconverged_steps", divergence_failures_},
        {"wall_penetration_steps", wall_failures_},
        {"max_wall_penetration", max_wall_penetration_},
        {"wall_corrections", 0},
        {"final_energy_change", sim.kinetic_energy() + sim.potential_energy() - initial_energy_}};
    std::ofstream out(directory_ / "summary.json");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << j.dump(2) << '\n';
}
} // namespace apple
