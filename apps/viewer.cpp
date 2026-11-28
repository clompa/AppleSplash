#include "output.h"
#include "polyscope/curve_network.h"
#include "polyscope/point_cloud.h"
#include "polyscope/polyscope.h"
#include "polyscope/view.h"
#include <array>
#include <iostream>
#include <memory>
#include <sstream>

namespace {

/**
 * @brief Register one point-cloud frame and its scalar/vector inspection fields.
 */
void display(const apple::Frame &f, double spacing) {
    auto *cloud = polyscope::registerPointCloud2D("water", f.position);
    cloud->setPointRadius(0.45 * spacing, false);
    cloud->setPointColor({0.1f, 0.45f, 0.85f});
    cloud->addScalarQuantity("relative density error", f.density_error)->setMapRange({-0.1, 0.1});
    cloud->addScalarQuantity("speed [m/s]", f.speed);
    cloud->addScalarQuantity("divergence [1/s]", f.divergence);
    cloud->addScalarQuantity("fluid neighbors", f.neighbors);
    cloud->addVectorQuantity2D("velocity [m/s]", f.velocity);
}

/**
 * @brief Draw the open tank and optionally show its stationary boundary samples.
 */
void tank(const apple::Simulation &sim, bool show_samples) {
    const auto &c = sim.config();
    if (show_samples) {
        auto *walls = polyscope::registerPointCloud2D("boundary samples", sim.boundaries().position);
        walls->setPointRadius(0.25 * c.spacing, false);
        walls->setPointColor({0.6f, 0.6f, 0.6f});
        walls->setEnabled(false);
    }
    apple::Positions points = {
        {c.tank.min.x(), c.tank.max.y()}, c.tank.min, {c.tank.max.x(), c.tank.min.y()}, c.tank.max};
    std::vector<std::array<std::size_t, 2>> edges = {{0, 1}, {1, 2}, {2, 3}};
    polyscope::registerCurveNetwork2D("tank", points, edges)->setRadius(0.15 * c.spacing, false);
}
} // namespace

/**
 * @brief Inspect live simulation or saved frames without coupling the numerical timestep to
 * rendering.
 */
int main(int argc, char **argv) {
    if (argc < 3) {
        std::cerr << "Usage: dam_viewer --live CONFIG | --replay RUN | --smoke CONFIG [PNG] | "
                     "--mock-smoke CONFIG\n";
        return 2;
    }
    try {
        const std::string mode = argv[1];
        const bool replay = mode == "--replay" || mode == "--replay-smoke",
                   smoke = mode == "--smoke" || mode == "--mock-smoke" || mode == "--replay-smoke";
        if (!replay && !smoke && mode != "--live")
            throw std::runtime_error("Unknown viewer mode");
        const std::filesystem::path input = argv[2];
        // Historical recordings may contain the retired support cutoff. Replay
        // never advances their physics; migrate obsolete settings only in memory.
        bool recorded_surface_samples = false;
        auto load_config = [&]() {
            if (!replay)
                return apple::Config::load(input);
            std::ifstream stream(input / "config.json");
            if (!stream)
                throw std::runtime_error("Cannot open replay config");
            apple::Json saved;
            stream >> saved;
            if (saved.contains("solver"))
                saved["solver"].erase("min_divergence_neighbors");
            recorded_surface_samples = saved.contains("boundaries");
            if (recorded_surface_samples && saved["boundaries"].contains("sample_spacing_ratio")) {
                auto &boundary = saved["boundaries"];
                if (boundary.contains("sample_spacing"))
                    throw std::runtime_error("Replay config contains both boundary spacing formats");
                const double spacing = saved.value("sampling", apple::Json::object())
                                           .value("particle_spacing", 0.01);
                boundary["sample_spacing"] = boundary.at("sample_spacing_ratio").get<double>() * spacing;
                boundary.erase("sample_spacing_ratio");
            }
            return apple::Config::parse(saved);
        };
        const auto c = load_config();
        auto sim = std::make_unique<apple::Simulation>(c);
        std::vector<std::pair<double, std::filesystem::path>> frames;

        // Replay reads the saved physical timestamps instead of advancing the solver.
        if (replay) {
            std::ifstream in(input / "frames.csv");
            std::string line;
            std::getline(in, line);
            while (std::getline(in, line)) {
                const auto comma = line.find(',');
                if (comma == std::string::npos)
                    throw std::runtime_error("Malformed frame index");
                frames.emplace_back(std::stod(line.substr(0, comma)),
                                    input / line.substr(comma + 1));
            }
            if (frames.empty())
                throw std::runtime_error("No recorded frames; enable write_frames in config");
        }

        // Initialize the rendering backend and a stable tank-centered planar view.
        polyscope::options::programName = "Splash & Float — 2D DFSPH";
        polyscope::options::usePrefsFile = false;
        polyscope::init(mode == "--mock-smoke" ? "openGL_mock" : smoke ? "openGL3_egl" : "");
        polyscope::view::style = polyscope::NavigateStyle::Planar;
        // Keep a consistent tank-centered view even when droplets spill far away.
        polyscope::options::automaticallyComputeSceneExtents = false;
        const apple::Vec2 pad = 0.05 * (c.tank.max - c.tank.min);
        polyscope::state::boundingBox =
            std::make_tuple(glm::vec3(c.tank.min.x() - pad.x(), c.tank.min.y() - pad.y(), 0.0),
                            glm::vec3(c.tank.max.x() + pad.x(), c.tank.max.y() + pad.y(), 0.0));
        polyscope::state::lengthScale = (c.tank.max - c.tank.min).norm();
        // Historical runs used a different sampler: do not draw today's samples over them.
        tank(*sim, !replay || recorded_surface_samples);
        int frame = 0, steps_per_refresh = 10;
        bool playing = false;
        std::string error;
        auto current = replay ? apple::read_frame(frames[0].second, frames[0].first)
                              : apple::current_frame(*sim);
        display(current, c.spacing);
        polyscope::view::resetCameraToHomeView();
        const double initial_energy = sim->kinetic_energy() + sim->potential_energy();

        // GUI events select a frame or advance an explicit number of simulation steps.
        polyscope::state::userCallback = [&]() {
            ImGui::Text("%s | t = %.6f s", replay ? "Recorded replay" : "Live (not recorded)",
                        current.time);
            if (!c.divergence_correction)
                ImGui::Text("Density-only DFSPH: divergence correction disabled");
            ImGui::Checkbox("Play", &playing);
            bool changed = false;
            if (replay) {
                if (ImGui::SliderInt("Frame", &frame, 0, static_cast<int>(frames.size()) - 1))
                    changed = true;
                if (ImGui::Button("Next frame") && frame + 1 < static_cast<int>(frames.size())) {
                    ++frame;
                    changed = true;
                }
                if (playing && frame + 1 < static_cast<int>(frames.size())) {
                    ++frame;
                    changed = true;
                } else if (frame + 1 == static_cast<int>(frames.size()))
                    playing = false;
            } else {
                ImGui::SliderInt("Steps per refresh", &steps_per_refresh, 1, 100);
                const bool single = ImGui::Button("Single step");
                if (ImGui::Button("Reset")) {
                    sim = std::make_unique<apple::Simulation>(c);
                    playing = false;
                    changed = true;
                    error.clear();
                }
                try {
                    const int count = single ? 1 : playing ? steps_per_refresh : 0;
                    for (int k = 0; k < count && !sim->finished(); ++k) {
                        sim->step();
                        changed = true;
                    }
                    if (sim->finished())
                        playing = false;
                } catch (const std::exception &e) {
                    error = e.what();
                    playing = false;
                }
                const auto &s = sim->stats();
                ImGui::Text("dt = %.6g | density iterations = %d | divergence = %d", s.dt,
                            s.density.iterations, s.divergence.iterations);
                if (c.divergence_correction) {
                    ImGui::Text("Residuals: %.3g / %.3g", s.density.final_mean,
                                s.divergence.final_mean);
                    ImGui::Text("Pressure/release residuals: %.3g / %.3g",
                                s.density.final_pressure_mean, s.divergence.final_pressure_mean);
                } else {
                    ImGui::Text("Density residual: %.3g | pressure/release: %.3g",
                                s.density.final_mean, s.density.final_pressure_mean);
                }
                ImGui::Text("Converged: %s / %s", s.density.converged ? "yes" : "NO",
                            !c.divergence_correction ? "n/a (disabled)" :
                            s.divergence.converged ? "yes" : "NO");
                ImGui::Text("K = %.5g J | U = %.5g J | delta E = %.5g J", sim->kinetic_energy(),
                            sim->potential_energy(),
                            sim->kinetic_energy() + sim->potential_energy() - initial_energy);
                ImGui::Text("Wall contact projections: %zu", s.wall_contacts);
            }
            if (!error.empty())
                ImGui::TextWrapped("Error: %s", error.c_str());
            if (changed) {
                current = replay ? apple::read_frame(frames[frame].second, frames[frame].first)
                                 : apple::current_frame(*sim);
                display(current, c.spacing);
            }
        };

        // Smoke mode renders a few frames; normal mode enters the interactive event loop.
        if (smoke) {
            if (!replay) {
                sim->step();
                current = apple::current_frame(*sim);
            } else {
                current = apple::read_frame(frames.back().second, frames.back().first);
            }
            display(current, c.spacing);
            polyscope::show(3);
            if (argc > 3)
                polyscope::screenshot(argv[3]);
        } else
            polyscope::show();
        polyscope::shutdown();
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "Viewer error: " << e.what() << '\n';
        return 1;
    }
}
