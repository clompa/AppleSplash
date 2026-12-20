#include "output.h"
#include "water_state.h"
#include "parallel.h"
#include <limits>
#include "rigid_geometry.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace apple {
namespace {
/** Axis names for per-axis CSV columns and frame headers: x, y and in 3D z. */
constexpr const char *axis_name[] = {"x", "y", "z"};

/** A D-component vector as a JSON array: [x, y] in 2D, [x, y, z] in 3D. */
template <int D> Json json_vector(const Vec<D> &v) {
    Json array = Json::array();
    for (int axis = 0; axis < D; ++axis)
        array.push_back(v[axis]);
    return array;
}
template <int D> Vec<D> read_vector(const Json &j) {
    Vec<D> v;
    for (int axis = 0; axis < D; ++axis)
        v[axis] = j.at(axis).get<double>();
    return v;
}
/** A vector as per-axis CSV columns: key_x, key_y (and key_z in 3D). */
template <int D> void put_axes(Json &values, const std::string &key, const Vec<D> &v) {
    for (int axis = 0; axis < D; ++axis)
        values[key + "_" + axis_name[axis]] = v[axis];
}

/** Angular quantities (Angular<D>): a number in 2D, a vector in 3D.
 * JSON: the number itself / an [x, y, z] array. CSV: one column "key" / key_x, key_y, key_z. */
Json json_angular(double w) { return w; }
Json json_angular(const Vec3 &w) { return json_vector<3>(w); }
template <int D> Angular<D> read_angular(const Json &j) {
    if constexpr (D == 2)
        return j.get<double>();
    else
        return read_vector<3>(j);
}
void put_angular(Json &values, const std::string &key, double w) { values[key] = w; }
void put_angular(Json &values, const std::string &key, const Vec3 &w) {
    put_axes<3>(values, key, w);
}
bool all_finite(double w) { return std::isfinite(w); }
bool all_finite(const Vec3 &w) { return w.allFinite(); }
/** Outflow is an explicit ledger, separate from pressure/contact work. */
template <int D> void append_removal_totals(Json &values, const RemovalTotals<D> &removed) {
    values["removed_particle_count"] = removed.count;
    values["removed_mass"] = removed.mass;
    values["removed_kinetic_energy"] = removed.kinetic_energy;
    values["removed_potential_energy"] = removed.potential_energy;
    values["removed_total_energy"] = removed.kinetic_energy + removed.potential_energy;
    put_axes<D>(values, "removed_momentum", removed.momentum);
    put_angular(values, "removed_world_angular_momentum", removed.angular_momentum);
}
/** Sum of components, only used inside finiteness checks (2D: the value itself). */
double component_sum(double w) { return w; }
double component_sum(const Vec3 &w) { return w.sum(); }

/** Dimension-specific body state: 2D pose is position + angle, spin is a scalar. */
Json body_pose_json(const RigidBody2D &body) {
    return {{"position", json_vector<2>(body.position)}, {"angle", body.angle},
            {"linear_velocity", json_vector<2>(body.linear_velocity)},
            {"angular_velocity", body.angular_velocity}};
}
void read_body_pose(const Json &record, RigidBody2D &body) {
    body.position = read_vector<2>(record.at("position"));
    body.angle = record.at("angle");
    body.linear_velocity = read_vector<2>(record.at("linear_velocity"));
    body.angular_velocity = record.at("angular_velocity");
    // Shape/material definitions remain authoritative in config.json.
    // Only pose and velocity are needed from this per-frame state.
    if (!body.position.allFinite() || !std::isfinite(body.angle) ||
        !body.linear_velocity.allFinite() || !std::isfinite(body.angular_velocity))
        throw std::runtime_error("Non-finite recorded body state");
}
double rotational_kinetic_energy(const RigidBody2D &body) {
    return 0.5 * body.inertia * body.angular_velocity * body.angular_velocity;
}
double spin_angular_momentum(const RigidBody2D &body) {
    return body.inertia * body.angular_velocity;
}
Json inertia_json(const RigidBody2D &body) { return body.inertia; }

/** 3D body state: position + unit quaternion [w, x, y, z]; spin is a world vector. */
Json body_pose_json(const RigidBody3D &body) {
    const auto &q = body.orientation;
    return {{"position", json_vector<3>(body.position)},
            {"orientation", {q.w(), q.x(), q.y(), q.z()}},
            {"linear_velocity", json_vector<3>(body.linear_velocity)},
            {"angular_velocity", json_vector<3>(body.angular_velocity)}};
}
void read_body_pose(const Json &record, RigidBody3D &body) {
    body.position = read_vector<3>(record.at("position"));
    const Json &q = record.at("orientation");
    body.orientation = Eigen::Quaterniond(q.at(0).get<double>(), q.at(1).get<double>(),
                                          q.at(2).get<double>(), q.at(3).get<double>());
    body.linear_velocity = read_vector<3>(record.at("linear_velocity"));
    body.angular_velocity = read_vector<3>(record.at("angular_velocity"));
    if (!body.position.allFinite() || !body.orientation.coeffs().allFinite() ||
        std::abs(body.orientation.norm() - 1.0) > 1e-8 ||
        !body.linear_velocity.allFinite() || !body.angular_velocity.allFinite())
        throw std::runtime_error("Non-finite recorded body state");
}
/** World inertia tensor R * I_body * R^T. */
Eigen::Matrix3d world_inertia(const RigidBody3D &body) {
    const Eigen::Matrix3d R = body.orientation.toRotationMatrix();
    return R * body.inertia * R.transpose();
}
double rotational_kinetic_energy(const RigidBody3D &body) {
    return 0.5 * body.angular_velocity.dot(world_inertia(body) * body.angular_velocity);
}
Vec3 spin_angular_momentum(const RigidBody3D &body) {
    return world_inertia(body) * body.angular_velocity;
}
Json inertia_json(const RigidBody3D &body) {
    Json rows = Json::array();
    for (int r = 0; r < 3; ++r)
        rows.push_back({body.inertia(r, 0), body.inertia(r, 1), body.inertia(r, 2)});
    return rows;
}

template <int D> Json body_states_json(const Simulation<D> &sim) {
    Json poses = Json::array();
    // Full-rate body trajectories are cheap scalar data. Fluid fields retain the
    // configured frame cadence; collision/force budgets use these exact states.
    for (std::size_t id = 0; id < sim.rigid_bodies().size(); ++id) {
        const auto &body = sim.rigid_bodies()[id];
        Json pose = body_pose_json(body);
        pose["body_index"] = id;
        pose["id"] = body.id;
        poses.push_back(pose);
    }
    return poses;
}

/** Contact events use absolute physical time in recordings; the solver uses a
 * local step offset. Reactions on the static tank are explicit and opposite.
 */
template <int D>
Json contact_event_json(const RigidContactEvent<D> &e, const Vec<D> &tank_origin) {
    return {{"body_index", e.body}, {"wall_segment", e.wall}, {"time", e.time},
        {"point", json_vector<D>(e.point)}, {"normal", json_vector<D>(e.normal)},
        {"body_origin", json_vector<D>(e.origin)},
        {"normal_velocity_before", e.normal_before}, {"normal_velocity_after", e.normal_after},
        {"body_impulse", json_vector<D>(e.impulse)},
        {"body_spin_impulse", json_angular(e.angular_impulse)},
        {"tank_impulse", json_vector<D>(Vec<D>(-e.impulse))},
        {"tank_angular_impulse", json_angular(-cross(Vec<D>(e.point - tank_origin), e.impulse))},
        {"kinetic_change", e.kinetic_change}};
}

template <int D> RigidContactEvent<D> read_contact_event(const Json &j) {
    return {j.at("body_index"), j.at("wall_segment"), j.at("time"),
        j.at("normal_velocity_before"), j.at("normal_velocity_after"), j.at("kinetic_change"),
        read_vector<D>(j.at("point")), read_vector<D>(j.at("normal")),
        read_vector<D>(j.at("body_origin")), read_vector<D>(j.at("body_impulse")),
        read_angular<D>(j.at("body_spin_impulse"))};
}

template <int D> Json rigid_contacts_json(const Simulation<D> &sim) {
    const auto &stats = sim.stats().rigid_contact;
    Json events = Json::array();
    for (auto e : stats.events) {
        e.time += sim.time()-sim.stats().dt;
        events.push_back(contact_event_json(e, sim.config().tank.min));
    }
    return {{"step", sim.step_count()}, {"time", sim.time()}, {"dt", sim.stats().dt},
        {"enabled", sim.config().rigid_contact.enabled},
        {"backend", "bullet"}, {"substeps", stats.substeps},
        {"step_completed", stats.step_completed},
        {"solver_iteration_limit", sim.config().rigid_contact.max_solver_iterations},
        {"impulse_to_bodies", json_vector<D>(stats.impulse)},
        {"world_angular_impulse_to_bodies", json_angular(stats.world_angular_impulse)},
        {"kinetic_change", stats.kinetic_change}, {"max_penetration", stats.max_penetration},
        {"events", events}, {"bodies", body_states_json(sim)}};
}

/** Observe physical fluid centers, never project/delete them against the object. */
template <int D> void append_object_diagnostics(Json &values, const Simulation<D> &sim) {
    if (sim.config().objects.empty()) return;
    const auto object = object_at_pose(sim.config().objects[0], sim.rigid_bodies()[1]);
    std::size_t inside = 0;
    double depth = 0;
    for (const auto &x : sim.particles().position) {
        // Outside centers need containment only. Compute a physical penetration
        // depth for interior centers, using the same exact triangle distance.
        if (object_distance_below(x, object, 0.0)) {
            ++inside;
            depth = std::max(depth, -object_distance(x, object));
        }
    }

    // Count/depth are endpoint diagnostics, NOT a proof of continuous containment.
    // Existing fluid–tank contact remains in its historical, separate CSV fields.
    values["fluid_object_inside_count"] = inside;
    values["fluid_object_inside_mass"] = inside*sim.config().mass();
    values["fluid_object_penetration_max"] = depth;
    values["fluid_object_entered_count"] = sim.stats().fluid_object_entered;
    const auto &contact = sim.stats().rigid_contact;
    values["rigid_contact_count"] = contact.events.size();
    put_axes<D>(values, "rigid_contact_impulse", contact.impulse);
    put_angular(values, "rigid_contact_world_angular_impulse", contact.world_angular_impulse);
    values["rigid_contact_delta_ke"] = contact.kinetic_change;
    values["rigid_contact_penetration_max"] = contact.max_penetration;
}

/** Serialize physical impulse totals without turning them into another force law. */
template <int D> Json impulse_json(const Impulse<D> &impulse) {
    if (!impulse.linear.allFinite() || !all_finite(impulse.angular))
        throw std::runtime_error("Non-finite pressure reaction");
    return {{"linear_impulse", json_vector<D>(impulse.linear)},
            {"angular_impulse", json_angular(impulse.angular)},
            {"applied_pairs", impulse.applied_pairs}};
}

template <int D>
Json stage_reactions_json(const PressureReactions<D> &stage, const Simulation<D> &sim,
                          bool enabled) {
    Json bodies = Json::array();
    for (std::size_t id = 0; id < stage.bodies.size(); ++id) {
        const auto &reaction = stage.bodies[id];
        // The angular reference is the SOLVE origin, which can differ from the
        // end-of-step recorded pose. Tank origin is tank.min, not its center.
        bodies.push_back({{"body_index", id}, {"id", sim.rigid_bodies().at(id).id},
            {"origin", json_vector<D>(reaction.origin)},
            {"warm_start", impulse_json(reaction.warm_start)},
            {"iterations", impulse_json(reaction.iterations)},
            {"total", impulse_json(reaction.total())}});
    }
    return {{"enabled", enabled}, {"bodies", bodies}};
}

/** Additional diagnostics for fluid + dynamic bodies; fixed walls are external.
 * Preserve historical fluid-only columns so their existing meaning does not change.
 */
template <int D> void append_dynamic_diagnostics(Json &values, const Simulation<D> &sim) {
    double kinetic = 0.0, potential = 0.0;
    Angular<D> angular = zero_angular<D>();
    Vec<D> momentum = Vec<D>::Zero();
    bool dynamic = false;
    for (const auto &body : sim.rigid_bodies()) {
        if (body.motion != BodyMotion::Dynamic)
            continue;
        dynamic = true;
        kinetic += 0.5 * body.mass * body.linear_velocity.squaredNorm() +
                   rotational_kinetic_energy(body);
        potential -= body.mass * sim.config().gravity.dot(body.position - sim.config().tank.min);
        momentum += body.mass * body.linear_velocity;
        angular += cross(body.position, Vec<D>(body.mass * body.linear_velocity)) +
                   spin_angular_momentum(body);
    }
    if (!dynamic)
        return;

    // Body spin and orbital angular momentum are about the WORLD origin. Fluid
    // angular momentum uses the same reference, rather than either solve center.
    const auto &fluid = sim.particles();
    for (std::size_t i = 0; i < fluid.position.size(); ++i)
        angular += cross(fluid.position[i], Vec<D>(sim.config().mass() * fluid.velocity[i]));
    values["dynamic_body_kinetic_energy"] = kinetic;
    values["dynamic_body_potential_energy"] = potential;
    put_axes<D>(values, "dynamic_body_momentum", momentum);
    values["coupled_kinetic_energy"] = sim.kinetic_energy() + kinetic;
    values["coupled_potential_energy"] = sim.potential_energy() + potential;
    values["coupled_total_energy"] = sim.kinetic_energy() + sim.potential_energy() + kinetic + potential;
    for (int axis = 0; axis < D; ++axis)
        values[std::string("coupled_momentum_") + axis_name[axis]] =
            values.at(std::string("momentum_") + axis_name[axis]).get<double>() + momentum[axis];
    put_angular(values, "coupled_angular_momentum", angular);
    if (!std::isfinite(kinetic + potential + component_sum(angular) + momentum.squaredNorm()))
        throw std::runtime_error("Non-finite dynamic-body diagnostic");
}
} // namespace

/**
 * @brief Collect physical-field statistics without altering the simulation.
 */
template <int D> Json diagnostics(const Simulation<D> &sim, double initial_energy) {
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
    Vec<D> center = Vec<D>::Zero(), momentum = Vec<D>::Zero();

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
    // Empty fluid is legal after removal. Use a safe denominator, then mark
    // undefined averages as null below; extensive quantities remain exact zeros.
    const double normalizer = static_cast<double>(std::max(std::size_t{1}, particle_count));
    center /= normalizer;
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
        {"density_mean", sum_density / normalizer},
        {"density_max", max_density},
        {"density_abs_error_mean", sum_error / normalizer},
        {"density_abs_error_max", max_error},
        {"density_signed_error_mean", sum_density / (normalizer * config.rest_density) - 1.0},
        {"density_error_rms", std::sqrt(squared_error / normalizer)},
        {"compression_mean", sum_compression / normalizer},
        {"compression_max", max_compression},
        {"bulk_count", bulk_count},
        {"bulk_density_abs_error_mean", bulk_count ? Json(bulk_error / bulk_count) : Json(nullptr)},
        {"bulk_density_error_rms",
         bulk_count ? Json(std::sqrt(bulk_squared / bulk_count)) : Json(nullptr)},
        {"bulk_divergence_rms",
         bulk_count ? Json(std::sqrt(bulk_div_squared / bulk_count)) : Json(nullptr)},
        {"divergence_mean", div_sum / normalizer},
        {"divergence_rms", std::sqrt(div_squared / normalizer)},
        {"divergence_abs_max", div_max},
        {"compression_rate_mean", rate_sum / normalizer},
        {"compression_rate_max", rate_max},
        {"dt_compression_rate_mean", step_stats.dt * rate_sum / normalizer},
        {"dt_compression_rate_max", step_stats.dt * rate_max},
        {"divergence_excluded_particles", excluded},
        {"density_iterations", step_stats.density.iterations},
        {"warm_start_history_resets", step_stats.warm_start_history_resets},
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
        {"wall_penetration_max", step_stats.wall_crossing_depth},
        {"wall_correction_count", 0},
        {"wall_contact_projections", step_stats.wall_contacts},
        {"contact_delta_ke", step_stats.contact_kinetic_change}};
    // Per-axis columns (center_x, center_y, ...; Json keeps keys sorted, so the CSV
    // column order does not depend on where they are inserted).
    put_axes<D>(values, "center", center);
    put_axes<D>(values, "momentum", momentum);
    put_axes<D>(values, "contact_impulse", step_stats.contact_impulse);
    put_angular(values, "contact_world_angular_impulse", step_stats.contact_world_angular_impulse);

    append_dynamic_diagnostics(values, sim);
    append_object_diagnostics(values, sim);
    append_removal_totals(values, sim.removed());
    values["initial_particle_count"] = particle_count + sim.removed().count;
    values["removed_this_step"] = step_stats.particle_removal.totals.count;
    const double outgoing_energy = sim.removed().kinetic_energy + sim.removed().potential_energy;
    values["energy_with_removed"] = kinetic + potential + outgoing_energy;
    values["energy_change_with_removed"] = kinetic + potential + outgoing_energy - initial_energy;
    if (values.contains("coupled_total_energy"))
        values["coupled_energy_with_removed"] =
            values.at("coupled_total_energy").get<double>() + outgoing_energy;

    // No center of mass or density/divergence averages exist without fluid.
    if (particle_count == 0) {
        for (const char *key : {"density_min", "density_max", "density_mean",
                 "density_abs_error_mean", "density_signed_error_mean", "density_error_rms",
                 "compression_mean", "divergence_mean", "divergence_rms",
                 "compression_rate_mean", "dt_compression_rate_mean"})
            values[key] = nullptr;
        for (int axis = 0; axis < D; ++axis)
            values[std::string("center_") + axis_name[axis]] = nullptr;
    }
    // Refuse invalid physical measurements rather than writing misleading CSV values.
    if (!std::isfinite(kinetic + potential + sum_density + div_squared))
        throw std::runtime_error("Non-finite diagnostic");
    return values;
}

/**
 * @brief Adapt simulation arrays to the fields exposed by the point-cloud viewer.
 */
template <int D> Frame<D> current_frame(const Simulation<D> &sim) {
    Frame<D> frame;
    const auto &particles = sim.particles();
    frame.id = particles.id;
    frame.position = particles.position;
    frame.velocity = particles.velocity;
    frame.time = sim.time();
    frame.bodies = sim.rigid_bodies();
    frame.contacts = sim.stats().rigid_contact.events;
    for (auto &event : frame.contacts)
        event.time += sim.time()-sim.stats().dt;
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
template <int D> Frame<D> read_frame(const std::filesystem::path &path, double time) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot open frame: " + path.string());
    Frame<D> frame;
    frame.time = time;
    std::string line;
    // Empty fluid is represented by a valid header, never by an empty/broken file.
    const std::string expected_header = D == 2 ?
        "id,x,y,vx,vy,density,density_error,divergence,support,fluid_neighbors,boundary_neighbors" :
        "id,x,y,z,vx,vy,vz,density,density_error,divergence,support,fluid_neighbors,boundary_neighbors";
    if (!std::getline(in, line) || line != expected_header)
        throw std::runtime_error("Malformed frame header");

    // A compacted frame keeps increasing permanent IDs, possibly with gaps.
    while (std::getline(in, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        std::size_t id;
        Vec<D> x, v;
        double density, error, divergence, support, neighbors, boundaries;
        bool ok = static_cast<bool>(row >> id);
        for (int axis = 0; axis < D; ++axis)
            ok = ok && static_cast<bool>(row >> x[axis]);
        for (int axis = 0; axis < D; ++axis)
            ok = ok && static_cast<bool>(row >> v[axis]);
        ok = ok && static_cast<bool>(row >> density >> error >> divergence >> support >>
                                     neighbors >> boundaries);
        if (!ok || line.front() == '-' || !x.allFinite() || !v.allFinite() ||
            (!frame.id.empty() && id <= frame.id.back()))
            throw std::runtime_error("Malformed frame row");
        frame.id.push_back(id);
        frame.position.push_back(x);
        frame.velocity.push_back(v);
        frame.density_error.push_back(error);
        frame.divergence.push_back(divergence);
        if constexpr (D == 2)
            frame.speed.push_back(std::hypot(v[0], v[1]));
        else
            frame.speed.push_back(std::hypot(v[0], v[1], v[2]));
        frame.neighbors.push_back(neighbors);
    }
    // A header-only CSV represents a valid state after all fluid was removed.

    // Moving geometry is recorded beside the fluid CSV at the identical time.
    // Old static runs lack this companion file and keep their original behavior.
    const auto body_path = path.parent_path() / (path.stem().string() + "_bodies.json");
    if (std::filesystem::exists(body_path)) {
        Json saved;
        std::ifstream(body_path) >> saved;
        if (std::abs(saved.at("time").get<double>() - time) > 1e-12)
            throw std::runtime_error("Body/fluid frame timestamps disagree");
        // A saved frame includes all contact events since the preceding frame,
        // even when an impact occurred between their fluid-recording timestamps.
        if (saved.contains("contacts"))
            for (const auto &event : saved.at("contacts"))
                frame.contacts.push_back(read_contact_event<D>(event));
        for (const auto &record : saved.at("bodies")) {
            RigidBody<D> body;
            if (record.at("body_index").get<std::size_t>() != frame.bodies.size())
                throw std::runtime_error("Nonsequential body IDs in frame");
            body.id = record.at("id").get<std::string>();
            read_body_pose(record, body);
            frame.bodies.push_back(body);
        }
    }
    return frame;
}

/**
 * @brief Initialize a new experiment directory and its reproducibility records.
 */
template <int D>
Recorder<D>::Recorder(const std::filesystem::path &directory, const Simulation<D> &sim)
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
    pressure_reactions_.exceptions(std::ios::failbit | std::ios::badbit);
    rigid_contacts_.exceptions(std::ios::failbit | std::ios::badbit);
    removals_.exceptions(std::ios::failbit | std::ios::badbit);
    diagnostics_.open(directory_ / "diagnostics.csv");
    frames_.open(directory_ / "frames.csv");
    pressure_reactions_.open(directory_ / "pressure_reactions.jsonl");
    rigid_contacts_.open(directory_ / "rigid_contacts.jsonl");
    removals_.open(directory_ / "particle_removals.jsonl");
    diagnostics_ << std::setprecision(17);
    frames_ << std::setprecision(17) << "time,file\n";

    // Preserve resolved parameters and build provenance alongside the trajectory.
    Json saved_config = sim.config().json();
    if (!sim.config().water_state.empty()) {
        // Keep the physical input beside this recording, just like mesh assets.
        std::filesystem::copy_file(sim.config().water_state, directory_ / "initial_water_state.json");
        saved_config["scene"]["water_state"] = "initial_water_state.json";
    }
    if constexpr (D == 3) {
        // Freeze the used asset alongside the trajectory. Recorded relative paths
        // remain valid when replaying or moving the WHOLE recording directory.
        for (std::size_t id = 0; id < sim.config().objects.size(); ++id) {
            const auto &asset = *sim.config().objects[id].asset;
            const auto relative = std::filesystem::path("assets") / asset.preparation_id;
            // Several objects may reuse one prepared asset with different poses.
            // Their geometry is identical, so freeze it once per preparation ID.
            if (!std::filesystem::exists(directory_ / relative))
                copy_mesh_asset(asset, directory_ / relative);
            saved_config["scene"]["objects"][id]["asset"] =
                (relative / "metadata.json").generic_string();
        }
    }
    std::ofstream(directory_ / "config.json") << saved_config.dump(2) << '\n';
    Json metadata = {{"source_commit_at_configure", APPLE_REV},
                     {"compiler", APPLE_COMPILER},
                     {"build_type", APPLE_BUILD_TYPE},
                     {"particle_count", sim.particles().position.size()},
                     {"candidate_particle_count", sim.config().lattice_size()},
                     {"initial_excluded_particle_count", sim.config().lattice_size() -
                                                          sim.particles().position.size()},
                     {"particle_mass", sim.config().mass()},
                     {"initial_fluid_mass", sim.config().mass() * sim.particles().position.size()},
                     {D == 2 ? "represented_area" : "represented_volume",
                      sim.config().particle_volume() * sim.particles().position.size()},
                     // Effective boundary support is geometric; it is not solid mass.
                     {"smoothing_length", sim.config().support_radius / 2.0},
                     {"units", D == 2 ? "SI, 2D slice with configured depth; density is volumetric"
                                      : "SI, 3D"},
                     {"viscosity", 0.0},
                     {"xsph_epsilon", sim.config().xsph_epsilon},
                     {"boundary_model", std::any_of(sim.config().objects.begin(), sim.config().objects.end(),
                         [](const ObjectConfig<D> &o) { return o.motion == BodyMotion::Kinematic; }) ?
                         "akinci2012_prescribed" : "akinci2012_static"},
                     {"boundary_target_spacing", sim.config().boundary_spacing},
                     {"boundary_inward_offset", sim.config().boundary_offset()}};
    // Runtime limit rather than a claim that every phase uses this many workers.
    metadata["parallel"] = {{"thread_limit", parallel_thread_limit()},
                             {"particle_threshold", parallel_particle_threshold}};
#ifdef _OPENMP
    metadata["parallel"]["backend"] = "OpenMP";
    metadata["parallel"]["openmp_version"] = _OPENMP;
#else
    metadata["parallel"]["backend"] = "serial";
#endif
    // This clearance only describes initialization; it is not a runtime collider.
    if (!sim.config().objects.empty())
        metadata["initial_object_center_clearance"] = 0.5 * sim.config().spacing;
    if (!sim.config().objects.empty()) {
        metadata["body_frame_pattern"] = "frames/frame_NNNNNN_bodies.json";
        metadata["boundary_weight_time_derivative"] = "omitted; V_b frozen within each solve";
        metadata["bodies"] = Json::array();
        for (std::size_t id = 0; id < sim.rigid_bodies().size(); ++id) {
            const auto &body = sim.rigid_bodies()[id];
            metadata["bodies"].push_back({{"body_index", id}, {"id", body.id},
                {"motion", motion_name(body.motion)}, {"mass", body.mass},
                {"inertia", inertia_json(body)}});
        }
        metadata["coupling"] = "boundary motion prescribed; reaction impulses recorded only";
        metadata["energy_scope"] = "historical energy fields: fluid only; coupled_*: fluid + dynamic bodies";
    }
    if constexpr (D == 3) {
        metadata["mesh_assets"] = Json::array();
        for (const auto &object : sim.config().objects)
            metadata["mesh_assets"].push_back({{"id", object.id},
                {"preparation_id", object.asset->preparation_id},
                {"physical_volume_m3", object.asset->physical_volume},
                {"sample_count", object.asset->samples.size()},
                {"sample_spacing_m", object.asset->sample_spacing},
                {"inward_offset_m", object.asset->inward_offset},
                {"physical_geometry", "closed prepared triangle mesh in original COM axes"},
                {"collision_geometry", "convex hull of physical vertices plus Bullet margin"},
                {"mass_property_geometry", "original physical solid, not collision hull"}});
    }
    metadata["pressure_reactions_file"] = "pressure_reactions.jsonl";
    if (!sim.config().water_state.empty()) {
        metadata["initial_water_state_file"] = "initial_water_state.json";
        metadata["water_state_restart"] = "positions/velocities retained; time and pressure/contact histories reset";
    }
    metadata["particle_removal"] = sim.config().json().at("particle_removal");
    metadata["particle_removals_file"] = "particle_removals.jsonl";
    metadata["particle_id_semantics"] = "permanent increasing IDs; gaps and empty frames allowed";
    metadata["removed_energy_reference"] = "at deletion; potential relative to tank.min; signed";
    metadata["rigid_contact"] = sim.config().json().at("rigid_contact");
    if constexpr (D == 2)
        metadata["rigid_backend"] = {{"name", "Bullet"}, {"version", "3.24"},
            {"precision", "double"}, {"dimensions", "planar XY; angular Z"}};
    else
        metadata["rigid_backend"] = {{"name", "Bullet"}, {"version", "3.24"},
            {"precision", "double"}, {"dimensions", "spatial XYZ"},
            {"inertia_frame", "internal principal axes; snapshots retain original asset axes"},
            {"gyroscopic_model", "Bullet implicit body-frame gyroscopic force"}};
    metadata["rigid_contact"]["friction"] = 0.0;
    metadata["rigid_contact"]["resolved_collision_margin"] = rigid_collision_margin(sim.config().rigid_contact, sim.config().spacing);
    metadata["rigid_contact"]["resolved_wall_thickness"] = rigid_wall_thickness(sim.config().rigid_contact, sim.config().spacing);
    metadata["rigid_contact"]["model"] = "Bullet planar convex shapes versus three finite outward-thickness wall boxes";
    metadata["rigid_contact"]["contact_processing_threshold"] = 0.0;
    metadata["rigid_contact"]["normal_stabilization"] = "Bullet split impulse; positional correction excluded from physical impulse/work ledger";
    metadata["rigid_contact"]["penetration_measurement"] = "Bullet manifold depths at solid substeps; not a swept nonpenetration proof";
    metadata["rigid_contact"]["completion_criterion"] = "finite planar engine state; constraint convergence is not independently certified";
    // Contact points and work describe applied manifold impulses at solid substeps.
    metadata["rigid_contact"]["event_semantics"] = "substep-end time; manifold body point and pre-integration origin; point velocities bracket substep; work sums applied normal impulses";
    if constexpr (D == 3) {
        // Contact approximations belong to the solid engine. Fluid interaction
        // still uses the unchanged physical mesh and prepared Akinci samples.
        metadata["rigid_contact"]["model"] = "physical-vertex convex hull versus five finite outward-thickness wall boxes";
        metadata["rigid_contact"]["completion_criterion"] = "finite spatial engine state; constraint convergence is not independently certified";
        metadata["rigid_contact"]["work_scope"] = "normal-impulse work at substep-start inertia; excludes gyroscopic integration and split positional stabilization";
    }
    metadata["rigid_contacts_file"] = "rigid_contacts.jsonl";
    metadata["fluid_object_contact"] = "Akinci pressure only; no geometric fluid-object fallback or friction";
    metadata["fluid_object_entry_measurement"] = "outside-to-inside physical-center endpoints; not all swept crossings";
    metadata["frame_contacts"] = "all rigid contact events since previous saved frame; absolute event times";
    if (std::any_of(sim.rigid_bodies().begin(), sim.rigid_bodies().end(),
                    [](const RigidBody<D> &b) { return b.motion == BodyMotion::Dynamic; })) {
        metadata["boundary_model"] = "akinci2012_dynamic_sequential";
        metadata["coupling"] = "sequential pressure coupling; dynamic response after both fluid solves";
    }
    metadata["pressure_reaction_units"] = "linear kg*m/s; angular kg*m^2/s about each stage origin";
    metadata["pressure_reaction_scope"] = "per-step applied pressure only; excludes geometric contact";
    std::ofstream(directory_ / "metadata.json") << metadata.dump(2) << '\n';
    // An interrupted process leaves an honest status, not a stale success record.
    std::ofstream(directory_ / "summary.json") << Json({{"status", "running"}}).dump(2) << '\n';
}

/**
 * @brief Save particle fields at full precision and register the frame timestamp.
 */
template <int D> void Recorder<D>::frame(const Simulation<D> &sim) {
    std::ostringstream name;
    name << "frames/frame_" << std::setw(6) << std::setfill('0') << frame_count_++ << ".csv";
    std::ofstream out(directory_ / name.str());
    out.exceptions(std::ios::failbit | std::ios::badbit);
    // Header: id, then x,y(,z), then vx,vy(,vz), then the scalar fields.
    out << std::setprecision(17) << "id";
    for (int axis = 0; axis < D; ++axis)
        out << ',' << axis_name[axis];
    for (int axis = 0; axis < D; ++axis)
        out << ",v" << axis_name[axis];
    out << ",density,density_error,divergence,support,fluid_neighbors,boundary_neighbors\n";

    // Each row is a stable particle ID with physical and neighborhood fields.
    const auto &p = sim.particles();
    for (std::size_t i = 0; i < p.position.size(); ++i) {
        out << p.id[i];
        for (int axis = 0; axis < D; ++axis)
            out << ',' << p.position[i][axis];
        for (int axis = 0; axis < D; ++axis)
            out << ',' << p.velocity[i][axis];
        out << ',' << sim.config().rest_density * p.density_ratio[i]
            << ',' << p.density_ratio[i] - 1.0 << ',' << p.divergence[i] << ','
            << p.density_ratio[i] << ',' << sim.fluid_neighbors()[i].size() - 1 << ','
            << sim.boundary_neighbors()[i].size() << '\n';
    }

    // Index by actual simulation time, which may differ from the requested frame cadence.
    frames_ << sim.time() << ',' << name.str() << '\n';
    frames_.flush();

    // Keep fluid CSV compatibility; append one readable JSON pose file per frame
    // when objects exist. The recorder cadence and physical timestamps are shared.
    if (!sim.config().objects.empty()) {
        const auto poses = body_states_json(sim);
        const auto fluid_path = directory_ / name.str();
        std::ofstream body_out(fluid_path.parent_path() / (fluid_path.stem().string() + "_bodies.json"));
        body_out.exceptions(std::ios::failbit | std::ios::badbit);
        Json contacts = Json::array();
        for (const auto &e : pending_contacts_)
            contacts.push_back(contact_event_json(e, sim.config().tank.min));
        body_out << Json({{"time", sim.time()}, {"bodies", poses}, {"contacts", contacts}}).dump(2) << '\n';
        pending_contacts_.clear();
    }
}

/**
 * @brief Append a complete diagnostic row and update run-wide extrema and failure counts.
 */
template <int D> void Recorder<D>::record(const Simulation<D> &sim) {
    const Json j = diagnostics(sim, initial_energy_);

    // Removal events are written every step, independently of frame cadence.
    // They retain outgoing state even though the particle no longer appears in frames.
    for (const auto &event : sim.stats().particle_removal.events) {
        removals_ << Json({{"step", sim.step_count()}, {"time", sim.time()}, {"id", event.id},
            {"position", json_vector<D>(event.position)}, {"velocity", json_vector<D>(event.velocity)},
            {"mass", event.mass}, {"momentum", json_vector<D>(Vec<D>(event.mass * event.velocity))},
            {"world_angular_momentum", json_angular(cross(event.position, Vec<D>(event.mass * event.velocity)))},
            {"kinetic_energy", event.kinetic_energy}, {"potential_energy", event.potential_energy}}).dump() << '\n';
    }
    removals_.flush();
    // Cache valid-sample accounting: finish() must not inspect a partially failed step.
    for (const auto &item : j.items())
        if (item.key().rfind("removed_", 0) == 0 || item.key() == "initial_particle_count" ||
            item.key().find("with_removed") != std::string::npos)
            last_removal_diagnostics_[item.key()] = item.value();

    // Complete per-step contact history is independent of fluid frame cadence.
    // Buffer events for replay only when frames are requested, avoiding growth in
    // headless diagnostic-only runs. Pending events span the saved-frame interval.
    rigid_contacts_ << rigid_contacts_json(sim).dump() << '\n';
    rigid_contacts_.flush();
    if (sim.config().write_frames)
        for (auto e : sim.stats().rigid_contact.events) {
            e.time += sim.time()-sim.stats().dt;
            pending_contacts_.push_back(e);
        }
    rigid_contact_count_ += sim.stats().rigid_contact.events.size();
    rigid_contact_work_ += sim.stats().rigid_contact.kinetic_change;
    max_rigid_penetration_ = std::max(max_rigid_penetration_, sim.stats().rigid_contact.max_penetration);
    // Bullet completion is finite-state completion, not the former custom
    // solver's near-machine-precision contact tolerance. Depth remains measured.
    if (!sim.stats().rigid_contact.step_completed)
        ++rigid_contact_failures_;

    // Wet containment is a separately reported FINDING. Solver completion must
    // not be presented as validation of fluid-object nonpenetration.
    if (j.contains("fluid_object_inside_count")) {
        peak_inside_ = std::max(peak_inside_, j.at("fluid_object_inside_count").get<std::size_t>());
        max_object_penetration_ = std::max(max_object_penetration_, j.at("fluid_object_penetration_max").get<double>());
        fluid_entries_ += sim.stats().fluid_object_entered;
    }

    // Cache coupled energies from valid records, just like the fluid reference.
    // Failed steps may leave invalid state, so finish() must not recompute them.
    if (j.contains("coupled_total_energy")) {
        last_coupled_energy_ = j.at("coupled_total_energy");
        if (!has_coupled_energy_)
            initial_coupled_energy_ = last_coupled_energy_;
        has_coupled_energy_ = true;
    }

    // Record EVERY step, including zero impulses initially. These are independent
    // of frame cadence and include tank reactions even in scenes without objects.
    // A skipped divergence stage stays explicitly disabled with zero impulses.
    pressure_reactions_ << Json({{"step", sim.step_count()}, {"time", sim.time()},
        {"dt", sim.stats().dt},
        {"density", stage_reactions_json(sim.stats().density_pressure, sim, true)},
        {"divergence", stage_reactions_json(sim.stats().divergence_pressure, sim,
                                            sim.config().divergence_correction)}}).dump() << '\n';
    pressure_reactions_.flush();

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
    last_divergence_rms_ = j.at("divergence_rms");
    peak_compression_mean_ =
        std::max(peak_compression_mean_, j.at("compression_mean").is_null() ? 0.0 : j.at("compression_mean").get<double>());
    peak_compression_max_ = std::max(peak_compression_max_, j.at("compression_max").get<double>());
    peak_divergence_rms_ = std::max(peak_divergence_rms_, last_divergence_rms_.is_null() ? 0.0 : last_divergence_rms_.get<double>());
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

    // Repeated time += dt accumulates roundoff. A constant 1e-12 tolerance was too
    // small after ~13,000 fixed steps and delayed frames by a whole timestep.
    // Scale only the scheduling tolerance; frame timestamps remain actual sim time.
    const double clock_tolerance = 8 * std::numeric_limits<double>::epsilon() *
                                   std::max(1.0, sim.time()) *
                                   std::max(1.0, static_cast<double>(sim.step_count()));
    // Save at most one frame per step and always include the final state when enabled.
    if (sim.config().write_frames && (sim.time() + clock_tolerance >= next_frame_ || sim.finished())) {
        frame(sim);
        next_frame_ = (std::floor((sim.time() + clock_tolerance) / sim.config().frame_interval) + 1.0) *
                      sim.config().frame_interval;
    }
}

/**
 * @brief Persist a final status and aggregate metrics from recorded samples.
 */
template <int D> Json Recorder<D>::finish(const Simulation<D> &sim, const std::string &error) {
    // A failed step may leave non-finite particle state; summarize the last CSV sample.
    const double final_energy = last_energy_;
    const double energy_change = final_energy - initial_energy_;
    // Relative change is meaningless when the initial total energy is near zero.
    const bool has_energy_reference = std::abs(initial_energy_) > 1e-12;
    const double wall_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
    const bool valid = error.empty() && sim.finished() && density_failures_ == 0 &&
                       divergence_failures_ == 0 && wall_failures_ == 0 && rigid_contact_failures_ == 0;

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

    j.update(last_removal_diagnostics_);
    if (!sim.config().objects.empty()) {
        j["rigid_contact_events"] = rigid_contact_count_;
        j["rigid_contact_enabled"] = sim.config().rigid_contact.enabled;
        j["rigid_contact_failures"] = rigid_contact_failures_;
        j["rigid_contact_last_attempt_step_completed"] = sim.stats().rigid_contact.step_completed;
        j["rigid_contact_last_attempt_max_penetration"] = sim.stats().rigid_contact.max_penetration;
        j["rigid_contact_last_attempt_substeps"] = sim.stats().rigid_contact.substeps;
        j["rigid_backend"] = D == 2 ? "Bullet 3.24 (double, planar)" : "Bullet 3.24 (double, spatial)";
        j["rigid_contact_completion_criterion"] = "finite state; not certified constraint convergence";
        j["rigid_contact_max_penetration"] = max_rigid_penetration_;
        j["rigid_contact_kinetic_change"] = rigid_contact_work_;
        j["fluid_object_peak_inside_count"] = peak_inside_;
        j["fluid_object_max_penetration"] = max_object_penetration_;
        j["fluid_object_endpoint_entries"] = fluid_entries_;
        j["fluid_object_containment_observation"] = peak_inside_ > 0 ?
            "penetration observed" : "no endpoint penetration observed; not a continuous guarantee";
    }
    if (has_coupled_energy_) {
        // Historical fields retain fluid-only semantics. Coupled energy adds only
        // dynamic bodies; static wall reactions remain external to this system.
        j["initial_coupled_energy"] = initial_coupled_energy_;
        j["final_coupled_energy"] = last_coupled_energy_;
        j["coupled_energy_change"] = last_coupled_energy_ - initial_coupled_energy_;
    }
    if (valid && sim.config().save_water_state) {
        if (sim.removed().count != 0)
            throw std::runtime_error("Cannot save reusable water after particle removal");
        write_water_state<D>(directory_ / "water_state.json", sim.config(), sim.particles(), sim.time());
        j["water_state_file"] = "water_state.json";
    }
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
    text << (summary.contains("initial_coupled_energy") ? "  Fluid energy change: " : "  Energy change: ");
    if (summary.at("final_energy_change_percent").is_null())
        text << "n/a (initial energy approximately zero)";
    else
        text << std::showpos << summary.at("final_energy_change_percent").get<double>() << "%"
             << std::noshowpos;
    text << " (" << std::showpos << summary.at("final_energy_change").get<double>()
         << std::noshowpos << " J; initial: " << summary.at("initial_energy").get<double>()
         << " J)\n";
    if (summary.contains("initial_coupled_energy"))
        text << "  Fluid + dynamic bodies energy change: " << summary.at("coupled_energy_change").get<double>()
             << " J; initial: " << summary.at("initial_coupled_energy").get<double>() << " J\n";
    text << std::setprecision(4) << "  Peak compression: mean "
         << 100.0 * summary.at("peak_compression_mean").get<double>() << "% | max "
         << 100.0 * summary.at("peak_compression_max").get<double>() << "%\n";
    text << "  Divergence RMS: final ";
    if (summary.at("final_divergence_rms").is_null())
        text << "n/a (no active fluid)";
    else
        text << summary.at("final_divergence_rms").get<double>();
    text << " | peak " << summary.at("peak_divergence_rms").get<double>() << " 1/s\n";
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

// Explicit instantiation for both dimensions.
template Json diagnostics<2>(const Simulation<2> &, double);
template Frame<2> current_frame<2>(const Simulation<2> &);
template Frame<2> read_frame<2>(const std::filesystem::path &, double);
template class Recorder<2>;
template Json diagnostics<3>(const Simulation<3> &, double);
template Frame<3> current_frame<3>(const Simulation<3> &);
template Frame<3> read_frame<3>(const std::filesystem::path &, double);
template class Recorder<3>;
} // namespace apple
