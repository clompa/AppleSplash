#include "output.h"
#include "mesh_display.h"
#include "rigid_geometry.h"
#include "polyscope/curve_network.h"
#include "polyscope/point_cloud.h"
#include "polyscope/polyscope.h"
#include "polyscope/view.h"
#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>

namespace {

/**
 * @brief Register one point-cloud frame and its scalar/vector inspection fields.
 */
template <int D> void display(const apple::Frame<D> &f, double spacing) {
    // A valid late frame can contain only the tank and rigid body after outflow.
    if (f.position.empty()) {
        if (polyscope::hasPointCloud("water"))
            polyscope::removePointCloud("water");
        return;
    }
    // Keep native coordinates: 3D frames must not be flattened onto an XY slice.
    auto *cloud = [&]() {
        if constexpr (D == 2)
            return polyscope::registerPointCloud2D("water", f.position);
        else
            return polyscope::registerPointCloud("water", f.position);
    }();
    cloud->setPointRadius(0.45 * spacing, false);
    cloud->setPointColor({0.1f, 0.45f, 0.85f});
    cloud->addScalarQuantity("relative density error", f.density_error)->setMapRange({-0.1, 0.1});
    cloud->addScalarQuantity("speed [m/s]", f.speed);
    cloud->addScalarQuantity("divergence [1/s]", f.divergence);
    cloud->addScalarQuantity("fluid neighbors", f.neighbors);
    cloud->addScalarQuantity("particle ID", f.id);
    if constexpr (D == 2)
        cloud->addVectorQuantity2D("velocity [m/s]", f.velocity);
    else
        cloud->addVectorQuantity("velocity [m/s]", f.velocity);
}

/**
 * @brief Draw physical geometry separately from the inward SPH support samples.
 */
std::vector<apple::RigidBody2D> frame_bodies(const apple::Simulation<2> &sim, const apple::Frame<2> &frame) {
    auto bodies = sim.rigid_bodies();
    if (frame.bodies.empty()) {
        for (const auto &body : bodies)
            if (body.motion != apple::BodyMotion::Static)
                throw std::runtime_error("Moving-body replay requires recorded body poses");
        return bodies; // Historical static recordings reconstruct the initial pose.
    }
    if (frame.bodies.size() != bodies.size())
        throw std::runtime_error("Recorded body count disagrees with scene");

    // Merge recorded state with physical shape definitions from the saved config.
    for (std::size_t id = 0; id < bodies.size(); ++id) {
        if (frame.bodies[id].id != bodies[id].id)
            throw std::runtime_error("Recorded body ID disagrees with scene");
        bodies[id].position = frame.bodies[id].position;
        bodies[id].angle = frame.bodies[id].angle;
        bodies[id].linear_velocity = frame.bodies[id].linear_velocity;
        bodies[id].angular_velocity = frame.bodies[id].angular_velocity;
    }
    return bodies;
}

void geometry(const apple::Simulation<2> &sim, const apple::Frame<2> &frame, bool show_samples) {
    const auto &c = sim.config();
    const auto bodies = frame_bodies(sim, frame);
    if (show_samples) {
        // Reconstruct each cloud from local samples and the CURRENT recorded/live
        // pose. Update existing structures so visibility toggles survive playback.
        for (std::size_t id = 0; id < bodies.size(); ++id) {
            apple::Positions2 samples;
            for (std::size_t b = 0; b < sim.boundaries().local_position.size(); ++b)
                if (sim.boundaries().body_id[b] == id)
                    samples.push_back(bodies[id].position +
                        apple::rotate(sim.boundaries().local_position[b], bodies[id].angle));
            const auto name = bodies[id].id + " boundary samples";
            if (polyscope::hasPointCloud(name)) {
                polyscope::getPointCloud(name)->updatePointPositions2D(samples);
            } else {
                auto *cloud = polyscope::registerPointCloud2D(name, samples);
                cloud->setPointRadius(0.25 * c.spacing, false);
                cloud->setPointColor({0.6f, 0.6f, 0.6f});
                cloud->setEnabled(false);
            }
        }
    }

    // The physical tank is separate from its pressure samples and remains open.
    apple::Positions2 points = {
        {c.tank.min.x(), c.tank.max.y()}, c.tank.min, {c.tank.max.x(), c.tank.min.y()}, c.tank.max};
    std::vector<std::array<std::size_t, 2>> edges = {{0, 1}, {1, 2}, {2, 3}};
    if (!polyscope::hasCurveNetwork("tank"))
        polyscope::registerCurveNetwork2D("tank", points, edges)->setRadius(0.15 * c.spacing, false);

    // All object outlines use their PHYSICAL dimensions. Rectangle corners are
    // drawn directly; no corner normals or special pressure terms are introduced.
    for (std::size_t id = 1; id < bodies.size(); ++id) {
        const auto &body = bodies[id];
        const auto outline = apple::body_outline(body);
        const auto name = body.id + " physical surface";
        if (polyscope::hasCurveNetwork(name)) {
            polyscope::getCurveNetwork(name)->updateNodePositions2D(outline);
        } else {
            std::vector<std::array<std::size_t, 2>> segments;
            for (std::size_t k = 0; k < outline.size(); ++k)
                segments.push_back({k, (k + 1) % outline.size()});
            auto *curve = polyscope::registerCurveNetwork2D(name, outline, segments);
            curve->setRadius(0.15 * c.spacing, false);
            curve->setColor({0.9f, 0.5f, 0.1f});
        }
    }

    // Replay markers include impacts since the previous saved frame, at their
    // actual event points/times. They are contact impulses, not pressure samples.
    const std::string contact_name = "recent object-tank contacts";
    if (frame.contacts.empty()) {
        polyscope::removePointCloud(contact_name, false);
    } else {
        apple::Positions2 points, impulses;
        for (const auto &event : frame.contacts) {
            points.push_back(event.point);
            impulses.push_back(event.impulse);
        }
        auto *cloud = polyscope::registerPointCloud2D(contact_name, points);
        cloud->setPointRadius(0.35*c.spacing, false);
        cloud->setPointColor({0.9f, 0.15f, 0.1f});
        cloud->addVectorQuantity2D("impulse to object [kg m/s]", impulses);
    }
}
/** Draw the five-face static 3D tank as a wireframe, with optional Akinci
 * samples. The top rim is visible; there is no surface closing the top.
 */
void geometry(const apple::Simulation<3> &sim, const apple::Frame<3> &frame, bool show_samples) {
    const auto &c = sim.config();
    apple::Positions3 vertices;
    for (int y = 0; y < 2; ++y)
        for (const auto &xz : std::array<std::array<int, 2>, 4>{{{0,0},{1,0},{1,1},{0,1}}})
            vertices.push_back({xz[0] ? c.tank.max.x() : c.tank.min.x(),
                                y ? c.tank.max.y() : c.tank.min.y(),
                                xz[1] ? c.tank.max.z() : c.tank.min.z()});
    std::vector<std::array<std::size_t, 2>> edges;
    for (std::size_t k = 0; k < 4; ++k) {
        edges.push_back({k, (k+1)%4});
        edges.push_back({k+4, (k+1)%4+4});
        edges.push_back({k, k+4});
    }
    if (!polyscope::hasCurveNetwork("tank"))
        polyscope::registerCurveNetwork("tank", vertices, edges)->setRadius(0.15*c.spacing, false);

    // Boundary samples describe SPH support, not the physical wireframe. Keep
    // their visibility toggle stable across recorded/live frame changes.
    if (show_samples && !polyscope::hasPointCloud("tank boundary samples")) {
        apple::Positions3 samples;
        for (std::size_t b = 0; b < sim.boundaries().position.size(); ++b)
            if (sim.boundaries().body_id[b] == 0)
                samples.push_back(sim.boundaries().position[b]);
        auto *cloud = polyscope::registerPointCloud("tank boundary samples", samples);
        cloud->setPointRadius(0.25*c.spacing, false);
        cloud->setPointColor({0.6f, 0.6f, 0.6f});
        cloud->setEnabled(false);
    }
    display_mesh_objects(sim, frame);
}

/** Establish fixed tank-based extents; escaped droplets never move the camera.
 * 2D keeps the historical planar framing. 3D uses y-up orbit navigation, with
 * the same oblique viewing direction as the mesh-preparation preview.
 */
template <int D> void configure_camera(const apple::Simulation<D> &sim) {
    const auto &c = sim.config();
    polyscope::options::automaticallyComputeSceneExtents = false;
    auto lower = c.tank.min, upper = c.tank.max;
    if constexpr (D == 2) {
        polyscope::view::style = polyscope::NavigateStyle::Planar;
        for (std::size_t id = 1; id < sim.rigid_bodies().size(); ++id) {
            const auto &body = sim.rigid_bodies()[id];
            const double radius = body.shape == apple::BodyShape::Circle ? body.radius : 0.5*body.size.norm();
            const apple::Vec2 extent = apple::Vec2::Constant(radius);
            const apple::Vec2 end = body.position + c.duration*body.linear_velocity;
            lower = lower.cwiseMin(body.position-extent).cwiseMin(end-extent);
            upper = upper.cwiseMax(body.position+extent).cwiseMax(end+extent);
        }
    } else {
        polyscope::view::style = polyscope::NavigateStyle::Turntable;
        polyscope::view::upDir = polyscope::UpDir::YUp;
        for (const auto &object : c.objects)
            for (const auto &local : object.asset->physical.vertices) {
                const apple::Vec3 point = object.position + object.orientation * local;
                lower = lower.cwiseMin(point);
                upper = upper.cwiseMax(point);
            }
    }

    // Polyscope's scene bounds are always 3D, even for a planar simulation.
    const apple::Vec<D> pad = 0.05*(upper-lower);
    glm::vec3 lo(0), hi(0);
    for (int axis = 0; axis < D; ++axis) {
        lo[axis] = lower[axis]-pad[axis];
        hi[axis] = upper[axis]+pad[axis];
    }
    polyscope::state::boundingBox = std::make_tuple(lo, hi);
    polyscope::state::lengthScale = (upper-lower).norm();
}

/** Fit the initial view after structures have been registered. */
template <int D> void home_view(const apple::Config<D> &c) {
    if constexpr (D == 2) {
        polyscope::view::resetCameraToHomeView();
    } else {
        const apple::Vec3 center = 0.5*(c.tank.min+c.tank.max);
        const double scale = (c.tank.max-c.tank.min).maxCoeff();
        polyscope::view::lookAt(glm::vec3(center.x()+1.3*scale, center.y()+0.9*scale,
                                         center.z()+1.5*scale),
                                glm::vec3(center.x(), center.y(), center.z()));
    }
}
} // namespace

/**
 * @brief Inspect live simulation or saved frames without coupling the numerical timestep to
 * rendering.
 */
template <int D> int run_viewer(int argc, char **argv) {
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
                return apple::Config<D>::load(input);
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
            return apple::Config<D>::parse(saved, std::filesystem::absolute(input));
        };
        const auto c = load_config();
        auto sim = std::make_unique<apple::Simulation<D>>(c);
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

        // Prefer EGL for graphical smoke tests; interactive mode uses the normal
        // desktop backend. Neither mode changes the numerical simulation order.
        polyscope::options::programName = "Splash & Float - " + std::to_string(D) + "D DFSPH";
        polyscope::options::usePrefsFile = false;
        polyscope::init(mode == "--mock-smoke" ? "openGL_mock" : smoke ? "openGL3_egl" : "");
        configure_camera(*sim);

        int frame = 0, steps_per_refresh = 10;
        bool playing = false;
        std::string error;
        auto current = replay ? apple::read_frame<D>(frames[0].second, frames[0].first)
                              : apple::current_frame(*sim);
        display(current, c.spacing);
        geometry(*sim, current, !replay || recorded_surface_samples);
        home_view(c);
        const double initial_energy = sim->kinetic_energy() + sim->potential_energy();

        // GUI events select a frame or advance an explicit number of simulation steps.
        polyscope::state::userCallback = [&]() {
            ImGui::Text("%s | t = %.6f s", replay ? "Recorded replay" : "Live (not recorded)",
                        current.time);
            if (!c.divergence_correction)
                ImGui::Text("Density-only DFSPH: divergence correction disabled");
            // Show the current pose, not the initial JSON pose during motion/replay.
            if constexpr (D == 2) {
                const auto poses = frame_bodies(*sim, current);
                for (std::size_t id = 1; id < poses.size(); ++id) {
                    const auto &body = poses[id];
                    ImGui::Text("%s | %s | %s", body.id.c_str(),
                        body.shape == apple::BodyShape::Circle ? "circle" : "rectangle",
                        apple::motion_name(body.motion));
                    ImGui::Text("center (%.3f, %.3f) m | angle %.3f rad", body.position.x(),
                                body.position.y(), body.angle);
                    ImGui::Text("velocity (%.3f, %.3f) m/s | omega %.3f rad/s",
                                body.linear_velocity.x(), body.linear_velocity.y(), body.angular_velocity);
                    if (body.motion == apple::BodyMotion::Dynamic)
                        ImGui::Text("mass %.4g kg | inertia %.4g kg m^2", body.mass, body.inertia);
                }
            }
            ImGui::Checkbox("Play", &playing);
            if constexpr (D == 2)
                ImGui::Text("Object-tank contact events in displayed interval: %zu", current.contacts.size());
            else {
                ImGui::Text("3D water | %zu particles", current.position.size());
                for (std::size_t index = 0; index < c.objects.size(); ++index) {
                    const auto &object = c.objects[index];
                    const auto &body = current.bodies.empty() ? sim->rigid_bodies()[index + 1]
                                                              : current.bodies[index + 1];
                    ImGui::Text("%s | %s mesh | mass %.4g kg", object.id.c_str(),
                                apple::motion_name(object.motion), object.density * object.asset->physical_volume);
                    ImGui::Text("center (%.3f, %.3f, %.3f) m", body.position.x(), body.position.y(), body.position.z());
                    ImGui::Text("speed %.3f m/s | angular speed %.3f rad/s",
                                body.linear_velocity.norm(), body.angular_velocity.norm());
                }
                if (!c.objects.empty())
                    ImGui::TextWrapped("Toggle physical mesh, inset mesh and boundary samples independently in Structures.");
            }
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
                    sim = std::make_unique<apple::Simulation<D>>(c);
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
                ImGui::Text("Fluid K = %.5g J | U = %.5g J | delta E = %.5g J", sim->kinetic_energy(),
                            sim->potential_energy(),
                            sim->kinetic_energy() + sim->potential_energy() - initial_energy);
                ImGui::Text("Wall contact projections: %zu", s.wall_contacts);
            }
            if (!error.empty())
                ImGui::TextWrapped("Error: %s", error.c_str());
            if (changed) {
                current = replay ? apple::read_frame<D>(frames[frame].second, frames[frame].first)
                                 : apple::current_frame(*sim);
                display(current, c.spacing);
                geometry(*sim, current, !replay || recorded_surface_samples);
            }
        };

        // Smoke mode renders a few frames; normal mode enters the interactive event loop.
        if (smoke) {
            if (!replay) {
                sim->step();
                current = apple::current_frame(*sim);
            } else {
                current = apple::read_frame<D>(frames.back().second, frames.back().first);
            }
            display(current, c.spacing);
            geometry(*sim, current, !replay || recorded_surface_samples);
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

/** Dispatch from the saved/configured dimension; old recordings default to 2D. */
int main(int argc, char **argv) {
    if (argc < 3) {
        std::cerr << "Usage: dam_viewer --live CONFIG | --replay RUN | --smoke CONFIG [PNG] | "
                     "--replay-smoke RUN [PNG] | --mock-smoke CONFIG\n";
        return 2;
    }
    try {
        const std::string mode = argv[1];
        const bool replay = mode == "--replay" || mode == "--replay-smoke";
        const auto config = replay ? std::filesystem::path(argv[2])/"config.json" :
                                     std::filesystem::path(argv[2]);
        return apple::config_dimension(config) == 3 ? run_viewer<3>(argc, argv) :
                                                     run_viewer<2>(argc, argv);
    } catch (const std::exception &e) {
        std::cerr << "Viewer error: " << e.what() << '\n';
        return 1;
    }
}
