#include "config.h"
#include "scene_initialization.h"
#include "rigid_geometry.h"
#include "rigid_mass.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <stdexcept>

namespace apple {
namespace {

/**
 * @brief Reject unknown fields rather than silently accepting configuration typos.
 */
void keys(const Json &j, std::initializer_list<const char *> allowed) {
    if (!j.is_object())
        throw std::runtime_error("Configuration sections must be objects");
    for (const auto &item : j.items()) {
        bool found = false;
        for (auto key : allowed)
            if (item.key() == key)
                found = true;
        if (!found)
            throw std::runtime_error("Unknown configuration key: " + item.key());
    }
}

/**
 * @brief Parse exactly D JSON components into an Eigen vector.
 */
template <int D> Vec<D> parse_vector(const Json &j) {
    if (!j.is_array() || j.size() != D)
        throw std::runtime_error("Expected a " + std::to_string(D) + "-component vector");
    Vec<D> v;
    for (int axis = 0; axis < D; ++axis)
        v[axis] = j.at(axis).get<double>();
    return v;
}

/**
 * @brief Parse required lower and upper bounds for one scene box (rectangle in 2D).
 */
template <int D> Box<D> parse_box(const Json &j) {
    keys(j, {"min", "max"});
    return {parse_vector<D>(j.at("min")), parse_vector<D>(j.at("max"))};
}

/**
 * @brief Encode any Eigen vector (2 or 3 components) as a JSON array.
 */
template <class Vector> Json json_array(const Vector &v) {
    Json array = Json::array();
    for (Eigen::Index k = 0; k < v.size(); ++k)
        array.push_back(v[k]);
    return array;
}

/** Kernel name recorded in and required from the config; it encodes the dimension. */
template <int D> std::string kernel_name() {
    return D == 2 ? "cubic_spline_2d" : "cubic_spline_3d";
}

/**
 * @brief Count complete lattice cells, tolerating roundoff near an integer ratio.
 */
std::size_t count(double length, double spacing) {
    return static_cast<std::size_t>(std::floor(length / spacing + 1e-9));
}

/** Parse physical geometry and initial motion; reject unsupported fields per shape.
 * 2D uses analytic shapes; 3D imports a prepared physical triangle mesh. */
template <int D> ObjectConfig<D> parse_object(const Json &j, const std::filesystem::path &base);
template <> ObjectConfig<2> parse_object<2>(const Json &j, const std::filesystem::path &) {
    const auto shape = j.at("shape").get<std::string>();
    const auto motion = j.value("motion", "static");
    if (shape != "circle" && shape != "rectangle")
        throw std::runtime_error("Supported object shapes are circle and rectangle");
    if (motion != "static" && motion != "kinematic" && motion != "dynamic")
        throw std::runtime_error("Supported object motion is static, kinematic or dynamic");
    if (shape == "circle")
        keys(j, {"id", "shape", "motion", "position", "radius", "density", "angle",
                 "linear_velocity", "angular_velocity"});
    else
        keys(j, {"id", "shape", "motion", "position", "size", "density", "angle",
                 "linear_velocity", "angular_velocity"});

    // Dimensions and material are explicit; omitted pose rates default to zero.
    ObjectConfig<2> object;
    object.shape = shape == "circle" ? BodyShape::Circle : BodyShape::Rectangle;
    object.motion = motion == "static" ? BodyMotion::Static :
                    motion == "kinematic" ? BodyMotion::Kinematic : BodyMotion::Dynamic;
    object.id = j.at("id").get<std::string>();
    object.position = parse_vector<2>(j.at("position"));
    if (object.shape == BodyShape::Circle)
        object.radius = j.at("radius").get<double>();
    else
        object.size = parse_vector<2>(j.at("size"));
    object.density = j.at("density").get<double>();
    object.angle = j.value("angle", 0.0);
    if (j.contains("linear_velocity"))
        object.linear_velocity = parse_vector<2>(j.at("linear_velocity"));
    object.angular_velocity = j.value("angular_velocity", 0.0);
    return object;
}

/** Mesh paths belong to the experiment file's directory, never the terminal's
 * working directory. A JSON-only parse may supply its base directory explicitly.
 */
template <> ObjectConfig<3> parse_object<3>(const Json &j, const std::filesystem::path &base) {
    keys(j, {"id", "shape", "asset", "motion", "position", "orientation", "density",
             "linear_velocity", "angular_velocity"});
    if (j.at("shape") != "mesh")
        throw std::runtime_error("3D objects require shape=mesh with a prepared asset");
    const auto motion = j.value("motion", "static");
    if (motion != "static" && motion != "kinematic" && motion != "dynamic")
        throw std::runtime_error("Supported object motion is static, kinematic or dynamic");
    ObjectConfig<3> object;
    object.motion = motion == "static" ? BodyMotion::Static :
                    motion == "kinematic" ? BodyMotion::Kinematic : BodyMotion::Dynamic;
    object.id = j.at("id").get<std::string>();
    object.position = parse_vector<3>(j.at("position"));
    object.density = j.at("density").get<double>();
    if (j.contains("linear_velocity"))
        object.linear_velocity = parse_vector<3>(j.at("linear_velocity"));
    if (j.contains("angular_velocity"))
        object.angular_velocity = parse_vector<3>(j.at("angular_velocity"));
    if (j.contains("orientation")) {
        const auto &q = j.at("orientation");
        if (!q.is_array() || q.size() != 4)
            throw std::runtime_error("orientation must be [w,x,y,z]");
        object.orientation = Eigen::Quaterniond(q[0].get<double>(), q[1].get<double>(),
                                                q[2].get<double>(), q[3].get<double>());
    }

    // Geometry and samples are already in metres and centered at physical COM.
    // Their scale and inset are immutable asset properties, not runtime options.
    const auto path = std::filesystem::path(j.at("asset").get<std::string>());
    object.asset = load_mesh_asset(path.is_absolute() ? path : base / path);
    object.size = object.asset->bounds.max - object.asset->bounds.min;
    for (const auto &x : object.asset->physical.vertices)
        object.radius = std::max(object.radius, x.norm());
    return object;
}

void require(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
bool positive(double v) {
    return std::isfinite(v) && v > 0.0;
}

/** Tank boundary sample intervals, bounded before any allocation.
 * Dimension-specific: 2D counts the bottom edge and the two side edges. */
double tank_sample_budget(const Vec2 &tank_size, double boundary_spacing, double offset) {
    return std::ceil((tank_size.x() + 2.0 * offset) / boundary_spacing) +
           2.0 * std::ceil((tank_size.y() + offset) / boundary_spacing);
}

/** 3D tank: floor (nx+1)(nz+1) plus four walls of ny levels; see sample_tank_surface. */
double tank_sample_budget(const Vec3 &tank_size, double boundary_spacing, double offset) {
    const double nx = std::max(1.0, std::ceil((tank_size.x() + 2.0 * offset) / boundary_spacing));
    const double ny = std::max(1.0, std::ceil((tank_size.y() + offset) / boundary_spacing));
    const double nz = std::max(1.0, std::ceil((tank_size.z() + 2.0 * offset) / boundary_spacing));
    return (nx + 1) * (nz + 1) + 2.0 * ny * (nz + 1) + 2.0 * ny * (nx - 1);
}

/** Checks of one 2D object; adds its boundary samples to the budget. */
void validate_object(const ObjectConfig<2> &object, const Config<2> &config,
                     double &boundary_intervals) {
    require(!object.id.empty() && object.id != "tank", "Object ID must be nonempty and not tank");
    require(object.position.allFinite() && std::isfinite(object.angle), "Non-finite object pose");
    require(positive(object.density), "Invalid object material density");
    require(object.shape == BodyShape::Circle || object.shape == BodyShape::Rectangle,
            "Unsupported object shape");
    require(object.motion == BodyMotion::Static || object.motion == BodyMotion::Kinematic ||
                object.motion == BodyMotion::Dynamic,
            "Unsupported object motion");
    require(object.linear_velocity.allFinite() && std::isfinite(object.angular_velocity),
            "Non-finite object velocity");
    require(object.motion != BodyMotion::Static ||
                (object.linear_velocity.isZero(0.0) && object.angular_velocity == 0.0),
            "Static objects require zero linear and angular velocities");

    // Count the combined sample budget before allocations. Circle and rectangle
    // samples share the global offset; neither physical shape may collapse.
    const double offset = config.boundary_offset(), spacing = config.boundary_spacing;
    if (object.shape == BodyShape::Circle) {
        require(positive(object.radius) && object.radius > offset,
                "Circle radius must exceed boundary inward offset");
        boundary_intervals += std::max(3.0, std::ceil(2.0 * std::acos(-1.0) *
                                  (object.radius - offset) / spacing));
    } else {
        require(object.size.allFinite() && (object.size.array() > 2.0 * offset).all(),
                "Both rectangle dimensions must exceed twice the boundary offset");
        const Vec2 inset = object.size - Vec2::Constant(2.0 * offset);
        boundary_intervals += 2.0 * std::ceil(inset.x() / spacing) +
                              2.0 * std::ceil(inset.y() / spacing);
    }

    // Physical mass/inertia must remain representable, independently of V_b.
    const auto properties = mass_properties(object, config.slice_depth);
    require(positive(properties.mass) && positive(properties.inertia),
            "Object mass and inertia must be positive and finite");

    // Only finite wall segments are solid; the top is open. This checks the
    // INITIAL pose, not future collisions along a prescribed trajectory.
    const auto &tank = config.tank;
    const Vec2 bottom_right(tank.max.x(), tank.min.y());
    const Vec2 top_left(tank.min.x(), tank.max.y());
    require(!object_penetrates_segment(object, tank.min, bottom_right) &&
                !object_penetrates_segment(object, tank.min, top_left) &&
                !object_penetrates_segment(object, bottom_right, tank.max),
            "Initial object penetrates a finite tank wall");
}

/** Check the physical mesh's initial pose and motion before building Bullet.
 * It may extend above the open rim; later solid contacts use a separate hull.
 */
void validate_object(const ObjectConfig<3> &object, const Config<3> &config, double &count) {
    require(!object.id.empty() && object.id != "tank", "Mesh object needs a non-tank ID");
    require(object.shape == BodyShape::Mesh && bool(object.asset), "3D requires a loaded mesh asset");
    require(object.motion == BodyMotion::Static || object.motion == BodyMotion::Kinematic ||
                object.motion == BodyMotion::Dynamic, "Unsupported object motion");
    require(object.linear_velocity.allFinite() && object.angular_velocity.allFinite(),
            "Non-finite object velocity");
    require(object.motion != BodyMotion::Static ||
                (object.linear_velocity.isZero(0.0) && object.angular_velocity.isZero(0.0)),
            "Static objects require zero linear and angular velocities");
    require(object.position.allFinite() && object.orientation.coeffs().allFinite() &&
                std::abs(object.orientation.norm() - 1.0) <= 1e-10,
            "Mesh pose needs finite position and unit quaternion");

    // The kernel controls numerical support; density controls physical mass.
    // Neither is allowed to silently change the prepared object's geometry.
    require(positive(object.density), "Object density must be finite and positive");
    require(object.asset->sample_spacing <= config.support_radius,
            "Prepared boundary spacing exceeds the experiment kernel support");
    const double ratio = object.density / object.asset->reference_density;
    const Eigen::Matrix3d inertia = ratio * object.asset->reference_inertia;
    require(positive(ratio * object.asset->reference_mass) && inertia.allFinite() &&
                (inertia.diagonal().array() > 0).all(),
            "Object mass/inertia scaling overflowed or underflowed");

    // Check transformed physical vertices, rather than the inset or sample cloud.
    for (const auto &local : object.asset->physical.vertices) {
        const Vec3 x = object.position + object.orientation * local;
        require(x.y() >= config.tank.min.y() && x.x() >= config.tank.min.x() &&
                    x.x() <= config.tank.max.x() && x.z() >= config.tank.min.z() &&
                    x.z() <= config.tank.max.z(),
                "Initial mesh intersects the floor/side wall bounds");
    }
    count += object.asset->samples.size();
}

/** Rerunnable JSON description of one 2D object. */
Json object_json(const ObjectConfig<2> &object) {
    Json definition = {{"id", object.id},
                       {"shape", object.shape == BodyShape::Circle ? "circle" : "rectangle"},
                       {"motion", motion_name(object.motion)},
                       {"position", json_array(object.position)},
                       {"density", object.density},
                       {"angle", object.angle},
                       {"linear_velocity", json_array(object.linear_velocity)},
                       {"angular_velocity", object.angular_velocity}};
    if (object.shape == BodyShape::Circle)
        definition["radius"] = object.radius;
    else
        definition["size"] = json_array(object.size);
    return definition;
}
Json object_json(const ObjectConfig<3> &object) {
    const auto &q = object.orientation;
    return {{"id", object.id},
            {"shape", "mesh"},
            {"motion", motion_name(object.motion)},
            {"asset", object.asset->metadata_path.string()},
            {"position", json_array(object.position)},
            {"orientation", {q.w(), q.x(), q.y(), q.z()}},
            {"density", object.density},
            {"linear_velocity", json_array(object.linear_velocity)},
            {"angular_velocity", json_array(object.angular_velocity)}};
}

} // namespace

int config_dimension(const std::filesystem::path &path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot open config: " + path.string());
    Json j;
    in >> j;
    if (!j.is_object() || !j.contains("dimension"))
        return 2;
    const auto &dimension = j.at("dimension");
    if (!dimension.is_number_integer() ||
        (dimension.get<int>() != 2 && dimension.get<int>() != 3))
        throw std::runtime_error("dimension must be the integer 2 or 3");
    return dimension.get<int>();
}

/**
 * @brief Read a configuration file and delegate semantic validation to parse().
 */
template <int D> Config<D> Config<D>::load(const std::filesystem::path &path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("Cannot open config: " + path.string());
    Json j;
    in >> j;
    return parse(j, std::filesystem::absolute(path).parent_path());
}

/**
 * @brief Resolve optional sections against defaults, then validate the complete scene.
 */
template <int D>
Config<D> Config<D>::parse(const Json &input, const std::filesystem::path &base_directory) {
    keys(input, {"dimension", "scene", "fluid", "sampling", "kernel", "boundaries", "solver", "time",
                 "output", "rigid_contact", "particle_removal"});
    Config config;

    // The dimension says which Config<D> may read this file. A missing key means 2D,
    // so every config written before 3D existed keeps working unchanged.
    if (input.contains("dimension")) {
        const auto &dimension = input.at("dimension");
        if (!dimension.is_number_integer())
            throw std::runtime_error("dimension must be the integer 2 or 3");
        if (dimension.get<int>() != D)
            throw std::runtime_error("Config has dimension " + std::to_string(dimension.get<int>()) +
                                     " but is read as a " + std::to_string(D) + "D config");
    } else if (D != 2) {
        throw std::runtime_error("A config without \"dimension\" is 2D");
    }

    // Scene bounds and initial particle motion.
    if (input.contains("scene")) {
        const auto &section = input.at("scene");
        keys(section, {"tank", "fluid_block", "initial_velocity", "objects", "water_state"});
        if (section.contains("tank"))
            config.tank = parse_box<D>(section.at("tank"));
        if (section.contains("fluid_block"))
            config.block = parse_box<D>(section.at("fluid_block"));
        if (section.contains("initial_velocity"))
            config.initial_velocity = parse_vector<D>(section.at("initial_velocity"));
        if (section.contains("water_state")) {
            const auto path = section.at("water_state").get<std::string>();
            if (path.empty())
                throw std::runtime_error("scene.water_state must be a nonempty path");
            config.water_state = std::filesystem::absolute(base_directory / path).lexically_normal();
        }
        // An omitted or empty array preserves the original tank-only scene.
        if (section.contains("objects")) {
            const auto &objects = section.at("objects");
            if (!objects.is_array() || objects.size() > 1)
                throw std::runtime_error("scene.objects must be an array with at most one object");
            for (const auto &object : objects)
                config.objects.push_back(parse_object<D>(object, base_directory));
        }
    }

    // Material scale and constant body acceleration.
    if (input.contains("fluid")) {
        const auto &section = input.at("fluid");
        keys(section, {"rest_density", "slice_depth", "gravity", "xsph_epsilon"});
        // A 2D slice has a depth; a 3D particle has a real volume, so the key makes no sense.
        if (D == 3 && section.contains("slice_depth"))
            throw std::runtime_error("fluid.slice_depth exists only in 2D configs");
        config.rest_density = section.value("rest_density", config.rest_density);
        config.slice_depth = section.value("slice_depth", config.slice_depth);
        config.xsph_epsilon = section.value("xsph_epsilon", config.xsph_epsilon);
        if (section.contains("gravity"))
            config.gravity = parse_vector<D>(section.at("gravity"));
    }

    // Particle resolution and an optional count assertion.
    if (input.contains("sampling")) {
        const auto &section = input.at("sampling");
        keys(section, {"particle_spacing", "expected_particle_count"});
        config.spacing = section.value("particle_spacing", config.spacing);
        if (section.contains("expected_particle_count")) {
            if (!section.at("expected_particle_count").is_number_integer())
                throw std::runtime_error("expected_particle_count must be an integer");
            const auto n = section.at("expected_particle_count").get<long long>();
            if (n <= 0)
                throw std::runtime_error("expected_particle_count must be positive");
            config.expected_count = static_cast<std::size_t>(n);
        }
    }

    // Default support follows spacing unless explicitly overridden: 4 spacings in 2D,
    // 2 in 3D (about 33 instead of 268 neighbours; the usual 3D choice).
    config.support_radius = (D == 2 ? 4.0 : 2.0) * config.spacing;
    if (input.contains("kernel")) {
        const auto &section = input.at("kernel");
        keys(section, {"type", "support_radius"});
        if (section.value("type", kernel_name<D>()) != kernel_name<D>())
            throw std::runtime_error("kernel.type must be " + kernel_name<D>() + " in a " +
                                     std::to_string(D) + "D config");
        config.support_radius = section.value("support_radius", config.support_radius);
    }

    // One surface sampling method; no legacy/model selector is maintained.
    if (input.contains("boundaries")) {
        const auto &section = input.at("boundaries");
        if (section.contains("sample_spacing_ratio"))
            throw std::runtime_error("sample_spacing_ratio is retired: use boundaries.sample_spacing "
                                     "in metres (old ratio times particle_spacing)");
        keys(section, {"sample_spacing", "inward_offset_ratio"});
        config.boundary_spacing = section.value("sample_spacing", config.boundary_spacing);
        config.boundary_offset_ratio =
            section.value("inward_offset_ratio", config.boundary_offset_ratio);
    }

    // DFSPH convergence, warm-history validity, and support diagnostics.
    if (input.contains("solver")) {
        const auto &section = input.at("solver");
        keys(section, {"type", "density_tolerance", "divergence_tolerance", "relaxation",
                       "min_density_iterations", "min_divergence_iterations", "max_iterations",
                       "min_divergence_neighbors", "bulk_support_threshold", "warm_start",
                       "divergence_correction", "warm_start_min_response"});
        if (section.value("type", "dfsph") != "dfsph")
            throw std::runtime_error("Only dfsph is implemented");
        config.density_tolerance = section.value("density_tolerance", config.density_tolerance);
        config.divergence_tolerance =
            section.value("divergence_tolerance", config.divergence_tolerance);
        config.relaxation = section.value("relaxation", config.relaxation);
        for (const auto *key : {"min_density_iterations", "min_divergence_iterations",
                                "max_iterations", "min_divergence_neighbors"})
            if (section.contains(key) && !section.at(key).is_number_integer())
                throw std::runtime_error(std::string(key) + " must be an integer");
        config.min_density_iterations =
            section.value("min_density_iterations", config.min_density_iterations);
        config.min_divergence_iterations =
            section.value("min_divergence_iterations", config.min_divergence_iterations);
        config.max_iterations = section.value("max_iterations", config.max_iterations);
        if (section.value("min_divergence_neighbors", 0) != 0)
            throw std::runtime_error("min_divergence_neighbors is retired: remove it; DFSPH now "
                                     "clamps the denominator without excluding particles");
        config.warm_start = section.value("warm_start", config.warm_start);
        config.warm_start_min_response =
            section.value("warm_start_min_response", config.warm_start_min_response);
        if (section.contains("divergence_correction") && !section.at("divergence_correction").is_boolean())
            throw std::runtime_error("divergence_correction must be a boolean");
        config.divergence_correction = section.value("divergence_correction", config.divergence_correction);
        config.bulk_support_threshold =
            section.value("bulk_support_threshold", config.bulk_support_threshold);
    }

    // Rigid contact is a separate geometric model, not Akinci fluid friction.
    if (input.contains("rigid_contact")) {
        const auto &section = input.at("rigid_contact");
        keys(section, {"enabled", "restitution", "restitution_threshold",
                       "max_solver_iterations", "max_substeps",
                       "collision_margin", "wall_thickness"});
        if (section.contains("enabled") && !section.at("enabled").is_boolean())
            throw std::runtime_error("rigid_contact.enabled must be boolean");
        for (const auto *key : {"max_solver_iterations", "max_substeps"})
            if (section.contains(key) && !section.at(key).is_number_integer())
                throw std::runtime_error(std::string("rigid_contact.")+key+" must be an integer");
        config.rigid_contact.enabled = section.value("enabled", true);
        config.rigid_contact.restitution = section.value("restitution", 0.0);
        config.rigid_contact.restitution_threshold = section.value("restitution_threshold", 0.05);
        config.rigid_contact.max_solver_iterations = section.value("max_solver_iterations", 64);
        config.rigid_contact.max_substeps = section.value("max_substeps", 4096);
        config.rigid_contact.collision_margin = section.value("collision_margin", 0.0);
        config.rigid_contact.wall_thickness = section.value("wall_thickness", 0.0);
    }

    // A separate fluid cutoff box, never a physical wall or a rigid-body constraint.
    if (input.contains("particle_removal")) {
        const auto &section = input.at("particle_removal");
        keys(section, {"enabled", "min", "max"});
        if (section.contains("enabled") && !section.at("enabled").is_boolean())
            throw std::runtime_error("particle_removal.enabled must be boolean");
        config.particle_removal.enabled = section.value("enabled", false);
        if (config.particle_removal.enabled && (!section.contains("min") || !section.contains("max")))
            throw std::runtime_error("Enabled particle removal requires explicit min and max");
        if (section.contains("min"))
            config.particle_removal.bounds.min = parse_vector<D>(section.at("min"));
        if (section.contains("max"))
            config.particle_removal.bounds.max = parse_vector<D>(section.at("max"));
    }

    // Fixed/adaptive timestep controls.
    if (input.contains("time")) {
        const auto &section = input.at("time");
        keys(section, {"duration", "initial_dt", "min_dt", "max_dt", "cfl", "adaptive"});
        config.duration = section.value("duration", config.duration);
        config.initial_dt = section.value("initial_dt", config.initial_dt);
        config.min_dt = section.value("min_dt", config.min_dt);
        config.max_dt = section.value("max_dt", config.max_dt);
        config.cfl = section.value("cfl", config.cfl);
        config.adaptive = section.value("adaptive", config.adaptive);
    }

    // Recording cadence; diagnostics themselves are written every step.
    if (input.contains("output")) {
        const auto &section = input.at("output");
        keys(section, {"frame_interval", "write_frames", "save_water_state"});
        config.frame_interval = section.value("frame_interval", config.frame_interval);
        config.write_frames = section.value("write_frames", config.write_frames);
        config.save_water_state = section.value("save_water_state", false);
    }
    config.validate();
    return config;
}

/**
 * @brief Count initial fluid cells along one axis without extending beyond the block.
 * Axis 0 = x (former nx()), 1 = y (former ny()), 2 = z.
 */
template <int D> std::size_t Config<D>::cell_count(int axis) const {
    return count(block.max[axis] - block.min[axis], spacing);
}

/**
 * @brief Candidate lattice size: nx*ny in 2D, nx*ny*nz in 3D.
 */
template <int D> std::size_t Config<D>::lattice_size() const {
    std::size_t size = 1;
    for (int axis = 0; axis < D; ++axis)
        size *= cell_count(axis);
    return size;
}

template <int D> std::size_t Config<D>::particle_count() const {
    return water_state.empty() ? initial_fluid_count(*this) : lattice_size();
}

/**
 * @brief Check geometry and numerical assumptions required by the reference solver.
 */
template <int D> void Config<D>::validate() const {
    // Geometry must be finite, nonempty, and contained in the tank initially.
    require(tank.min.allFinite() && tank.max.allFinite() && block.min.allFinite() &&
                block.max.allFinite(),
            "Non-finite box");
    require((tank.max.array() > tank.min.array()).all() &&
                (block.max.array() > block.min.array()).all(),
            "Boxes need positive dimensions");
    require(tank.contains(block.min) && tank.contains(block.max),
            "Initial fluid block must be inside tank");
    require(initial_velocity.allFinite() && gravity.allFinite(), "Non-finite velocity or gravity");
    // Enabled cutoffs must surround the entire physical tank. No implicit bounds
    // are guessed from resolution, so moving the scene remains an explicit choice.
    if (particle_removal.enabled) {
        const auto &bounds = particle_removal.bounds;
        require(bounds.min.allFinite() && bounds.max.allFinite() &&
                    (bounds.max.array() > bounds.min.array()).all(),
                "Particle removal needs finite, positive box dimensions");
        require(bounds.contains(tank.min) && bounds.contains(tank.max),
                "Particle removal box must contain the tank");
    }
    // Fraction of the way toward the neighbour average; above 1 it overshoots. NaN fails too.
    require(xsph_epsilon >= 0.0 && xsph_epsilon <= 1.0, "XSPH epsilon must be in [0, 1]");

    // Sampling and kernel scales must produce a practical, nonempty lattice.
    require(positive(spacing) && positive(rest_density) && positive(slice_depth) &&
                positive(support_radius),
            "Invalid particle or kernel scale");
    require(support_radius >= 2.0 * spacing && support_radius <= 8.0 * spacing,
            "Support radius must be between 2 and 8 particle spacings");
    require(positive(boundary_spacing) &&
                boundary_spacing <= support_radius,
            "Boundary sample spacing must be positive and no larger than kernel support");
    require(positive(boundary_offset_ratio) && positive(boundary_offset()) &&
                boundary_offset() < support_radius,
            "Boundary inward offset must be positive and smaller than kernel support");

    // Bound candidate allocations before generating either surface or fluid samples.
    double boundary_intervals =
        tank_sample_budget(Vec<D>(tank.max - tank.min), boundary_spacing, boundary_offset());
    require(std::isfinite(boundary_intervals) && boundary_intervals + 1 <= 1000000,
            "Boundary sampling exceeds one million samples");
    require((block.max - block.min).maxCoeff() / spacing < 100000 &&
                (tank.max - tank.min).maxCoeff() / spacing < 100000,
            "Scene too large for this reference implementation");
    bool lattice_nonempty = true;
    for (int axis = 0; axis < D; ++axis)
        lattice_nonempty = lattice_nonempty && cell_count(axis) > 0;
    require(lattice_nonempty && lattice_size() <= 1000000,
            "Fluid lattice is empty or exceeds one million particles");

    // Physical geometry is distinct from the inward sample ring. Material density
    // sets physical mass/inertia and must not scale SPH support weights.
    require(!save_water_state || objects.empty(), "Saving water state requires a water-only scene");
    require(objects.size() <= 1, "Only one object is supported initially");
    for (const auto &object : objects)
        validate_object(object, *this, boundary_intervals);
    require(std::isfinite(boundary_intervals) && boundary_intervals + 1 <= 1000000,
            "Combined boundary sampling exceeds one million samples");
    const auto retained_count = particle_count();
    require(retained_count > 0, "Objects exclude all initial fluid particles");
    require(!expected_count || *expected_count == retained_count,
            "expected_particle_count disagrees with retained initial particles");

    // Bullet contact scales are physical distances; zero selects a documented
    // resolution-aware default. Keep margins smaller than each physical feature.
    require(std::isfinite(rigid_contact.collision_margin) && rigid_contact.collision_margin >= 0 &&
                std::isfinite(rigid_contact.wall_thickness) && rigid_contact.wall_thickness >= 0,
            "Rigid collision margin/wall thickness must be finite and nonnegative");
    const double margin = rigid_collision_margin(rigid_contact, spacing);
    require(margin < 0.25*rigid_wall_thickness(rigid_contact, spacing),
            "Rigid collision margin must be less than one quarter of wall thickness");
    for (const auto &object : objects)
        require(margin < (object.shape == BodyShape::Circle ? object.radius/4 : object.size.minCoeff()/8),
                "Rigid collision margin is too large for the object");

    // Restitution controls rigid impact only; friction is explicitly zero here.
    require(std::isfinite(rigid_contact.restitution) && rigid_contact.restitution >= 0 &&
                rigid_contact.restitution <= 1, "Rigid restitution must be in [0, 1]");
    require(std::isfinite(rigid_contact.restitution_threshold) && rigid_contact.restitution_threshold >= 0,
            "Rigid restitution threshold must be nonnegative");
    require(rigid_contact.max_solver_iterations > 0 && rigid_contact.max_solver_iterations <= 10000 &&
                rigid_contact.max_substeps > 0 && rigid_contact.max_substeps <= 10000,
            "Rigid contact iteration limits must be in [1, 10000]");

    // Timestep bounds must be ordered; residual tolerances and relaxation must be positive.
    require(positive(duration) && positive(initial_dt) && positive(min_dt) && positive(max_dt),
            "Invalid times");
    require(min_dt <= initial_dt && initial_dt <= max_dt, "Require min_dt <= initial_dt <= max_dt");
    require(positive(cfl) && cfl <= 0.5, "CFL must be in (0, 0.5]");
    require(positive(density_tolerance) && positive(divergence_tolerance),
            "Tolerances must be positive fractions");
    require(positive(relaxation) && relaxation <= 1.0, "Relaxation must be in (0, 1]");
    require(std::isfinite(warm_start_min_response) && warm_start_min_response >= 0,
            "warm_start_min_response must be finite and nonnegative");

    // Iteration minima, support criteria, and output cadence must be usable.
    require(min_density_iterations >= 1 && min_divergence_iterations >= 1 &&
                max_iterations >= min_density_iterations &&
                max_iterations >= min_divergence_iterations,
            "Invalid iteration limits");
    require(positive(bulk_support_threshold) && bulk_support_threshold <= 1.0,
            "Invalid support criteria");
    require(positive(frame_interval), "Frame interval must be positive");
}

/**
 * @brief Build a rerunnable JSON description of the resolved configuration.
 */
template <int D> Json Config<D>::json() const {
    Json j = {
        // Always recorded, also for 2D, so every run states its dimension explicitly.
        {"dimension", D},
        {"scene",
         {{"tank", {{"min", json_array(tank.min)}, {"max", json_array(tank.max)}}},
          {"fluid_block", {{"min", json_array(block.min)}, {"max", json_array(block.max)}}},
          {"initial_velocity", json_array(initial_velocity)}}},
        // Physical material and spatial resolution are recorded independently.
        {"fluid",
         {{"rest_density", rest_density},
          {"gravity", json_array(gravity)},
          {"xsph_epsilon", xsph_epsilon}}},
        {"sampling", {{"particle_spacing", spacing}, {"expected_particle_count", particle_count()}}},
        {"kernel", {{"type", kernel_name<D>()}, {"support_radius", support_radius}}},
        {"boundaries", {{"sample_spacing", boundary_spacing},
                        {"inward_offset_ratio", boundary_offset_ratio}}},
        // Preserve the exact projection controls, including the divergence ablation.
        {"solver",
         {{"type", "dfsph"},
          {"density_tolerance", density_tolerance},
          {"divergence_tolerance", divergence_tolerance},
          {"relaxation", relaxation},
          {"min_density_iterations", min_density_iterations},
          {"min_divergence_iterations", min_divergence_iterations},
          {"max_iterations", max_iterations},
          {"warm_start", warm_start},
          {"warm_start_min_response", warm_start_min_response},
          {"divergence_correction", divergence_correction},
          {"bulk_support_threshold", bulk_support_threshold}}},
        // Save time integration and recording cadence for reproducible reruns.
        {"time",
         {{"duration", duration},
          {"initial_dt", initial_dt},
          {"min_dt", min_dt},
          {"max_dt", max_dt},
          {"cfl", cfl},
          {"adaptive", adaptive}}},
        {"output", {{"frame_interval", frame_interval}, {"write_frames", write_frames}}}};
    if (!water_state.empty())
        j["scene"]["water_state"] = water_state.string();
    if (save_water_state)
        j["output"]["save_water_state"] = true;
    // Always freeze the cutoff policy; omitted input remains explicitly disabled.
    j["particle_removal"] = {{"enabled", particle_removal.enabled},
        {"min", json_array(particle_removal.bounds.min)},
        {"max", json_array(particle_removal.bounds.max)}};
    if (D == 2)
        j["fluid"]["slice_depth"] = slice_depth; // 2D only
    j["rigid_contact"] = {{"enabled", rigid_contact.enabled}, {"restitution", rigid_contact.restitution},
        {"restitution_threshold", rigid_contact.restitution_threshold},
        {"max_solver_iterations", rigid_contact.max_solver_iterations},
        {"max_substeps", rigid_contact.max_substeps},
        {"collision_margin", rigid_contact.collision_margin}, {"wall_thickness", rigid_contact.wall_thickness}};
    // Save initial geometry and prescribed velocities. Frame records contain the
    // actual later poses; replay must not infer moving geometry from this alone.
    if (!objects.empty()) {
        j["scene"]["objects"] = Json::array();
        for (const auto &object : objects)
            j["scene"]["objects"].push_back(object_json(object));
    }
    return j;
}

// Explicit instantiation for both dimensions (3D: no objects yet).
template struct Config<2>;
template struct Config<3>;
} // namespace apple
