#include "boundary_volume.h"
#include "mesh_geometry.h"
#include "output.h"
#include "rigid_geometry.h"
#include <chrono>
#include <iomanip>
#include <iostream>
#include <map>
#include <openssl/evp.h>
#include <sstream>

using namespace apple;
namespace {
void check(bool condition, const std::string &message) {
    if (!condition)
        throw std::runtime_error(message);
}
template <typename Function> void rejects(Function function, const std::string &message) {
    bool rejected = false;
    try {
        function();
    } catch (const std::exception &) {
        rejected = true;
    }
    check(rejected, message);
}

/** Test fixtures use real exported files and their SHA256s, without depending on
 * the user's prepared cache or running the offline Python sampling pipeline.
 */
std::string hash_file(const std::filesystem::path &file) {
    std::ifstream input(file, std::ios::binary);
    const std::string contents((std::istreambuf_iterator<char>(input)), {});
    unsigned char digest[EVP_MAX_MD_SIZE];
    unsigned size = 0;
    check(EVP_Digest(contents.data(), contents.size(), digest, &size, EVP_sha256(), nullptr) == 1,
          "fixture hash failed");
    std::ostringstream result;
    for (unsigned i = 0; i < size; ++i)
        result << std::hex << std::setw(2) << std::setfill('0') << unsigned(digest[i]);
    return result.str();
}

/** A 10 cm cube, with outward triangles and a smaller inset cube. Its exact
 * volume and reference inertia let us check material scaling independently.
 */
Json write_fixture(const std::filesystem::path &directory) {
    std::filesystem::create_directories(directory);
    const std::array<std::array<int, 3>, 8> vertices{{{-1, -1, -1},
                                                      {1, -1, -1},
                                                      {1, 1, -1},
                                                      {-1, 1, -1},
                                                      {-1, -1, 1},
                                                      {1, -1, 1},
                                                      {1, 1, 1},
                                                      {-1, 1, 1}}};
    const std::array<std::array<int, 3>, 12> faces{{{1, 3, 2},
                                                    {1, 4, 3},
                                                    {5, 6, 7},
                                                    {5, 7, 8},
                                                    {1, 2, 6},
                                                    {1, 6, 5},
                                                    {4, 8, 7},
                                                    {4, 7, 3},
                                                    {1, 5, 8},
                                                    {1, 8, 4},
                                                    {2, 3, 7},
                                                    {2, 7, 6}}};
    for (const auto &name : {"physical_mesh.obj", "inset_mesh.obj"}) {
        std::ofstream out(directory / name);
        const double radius = std::string(name) == "physical_mesh.obj" ? 0.05 : 0.04;
        for (const auto &v : vertices)
            out << "v " << radius * v[0] << ' ' << radius * v[1] << ' ' << radius * v[2] << '\n';
        for (const auto &f : faces)
            out << "f " << f[0] << ' ' << f[1] << ' ' << f[2] << '\n';
    }

    // CSV is the runtime interchange format. NPZ is frozen/hashed for portable
    // offline inspection; the C++ loader deliberately does not interpret it.
    std::ofstream csv(directory / "samples.csv");
    csv << "sample_id,x_m,y_m,z_m\n";
    for (std::size_t i = 0; i < vertices.size(); ++i)
        csv << i << ',' << 0.04 * vertices[i][0] << ',' << 0.04 * vertices[i][1] << ','
            << 0.04 * vertices[i][2] << '\n';
    csv.close();
    std::ofstream(directory / "samples.npz") << "opaque offline fixture";
    Json j = {{"schema_version", 1},
              {"stage", "boundary_samples"},
              {"status", "completed"},
              {"preparation_id", std::string(64, 'a')},
              {"sampling",
               {{"sampling_checks_passed", true},
                {"sample_count", 8},
                {"coordinate_units", "m"},
                {"up_axis", "y"},
                {"frame", "physical_body_com"},
                {"target_spacing_m", 0.08},
                {"inward_offset_m", 0.01}}},
              {"inset", {{"inset_checks_passed", true}}},
              {"inspection",
               {{"solid_checks_passed", true},
                {"coordinate_units", "m"},
                {"frame", "body_com"},
                {"mass_properties",
                 {{"model", "uniform_density_solid"},
                  {"source_geometry", "physical_mesh"},
                  {"frame", "body_com"},
                  {"inertia_about", "physical_center_of_mass"},
                  {"reference_density_kg_m3", 1},
                  {"mass_reference_kg", 0.001},
                  {"volume_m3", 0.001},
                  {"center_of_mass_m", {0, 0, 0}},
                  {"inertia_reference_kg_m2",
                   {{1e-5 / 6, 0, 0}, {0, 1e-5 / 6, 0}, {0, 0, 1e-5 / 6}}}}}}}};
    for (const auto &name : {"physical_mesh.obj", "inset_mesh.obj", "samples.csv", "samples.npz"})
        j["file_sha256"][name] = hash_file(directory / name);
    std::ofstream(directory / "metadata.json") << j.dump(2);
    return j;
}

/** A small scene that intersects the cube, so initialization must remove fluid. */
Json scene() {
    return {{"dimension", 3},
            {"scene",
             {{"tank", {{"min", {0, 0, 0}}, {"max", {0.3, 0.3, 0.3}}}},
              {"fluid_block", {{"min", {0, 0, 0}}, {"max", {0.3, 0.15, 0.3}}}},
              {"objects", Json::array({{{"id", "cube"},
                                        {"shape", "mesh"},
                                        {"asset", "asset/metadata.json"},
                                        {"motion", "static"},
                                        {"position", {0.15, 0.15, 0.15}},
                                        {"density", 900}}})}}},
            {"sampling", {{"particle_spacing", 0.05}}},
            {"time", {{"duration", 0.001}, {"initial_dt", 0.001}, {"max_dt", 0.001}}},
            {"solver", {{"divergence_tolerance", 0.001}}}};
}

/** Signed distances must follow the physical triangle surface, not the inset
 * or the bounding sphere. Rigid rotation must preserve these distances.
 */
void geometry_test(const MeshAsset &asset) {
    check(std::abs(mesh_distance(asset, Vec3::Zero()) + 0.05) < 1e-14, "inside distance");
    check(std::abs(mesh_distance(asset, Vec3(0.06, 0.06, 0)) - std::sqrt(2) * 0.01) < 1e-14,
          "Euclidean corner distance");
    check(std::abs(mesh_distance(asset, Vec3(0.045, 0, 0)) + 0.005) < 1e-14,
          "physical surface, not inset, determines containment");
}

/** Build a closed U-shaped prism from ten joined cubic cells. Internal faces
 * are omitted and shared vertices are merged, leaving one oriented surface.
 * Its physical COM is in the EMPTY notch: a valid solid need not contain its COM.
 */
MeshAsset concave_prism() {
    MeshAsset asset;
    const std::array<std::array<int, 3>, 8> corners{
        {{0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}, {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}};
    const std::array<std::array<int, 3>, 12> faces{{{0, 2, 1},
                                                    {0, 3, 2},
                                                    {4, 5, 6},
                                                    {4, 6, 7},
                                                    {0, 1, 5},
                                                    {0, 5, 4},
                                                    {3, 7, 6},
                                                    {3, 6, 2},
                                                    {0, 4, 7},
                                                    {0, 7, 3},
                                                    {1, 2, 6},
                                                    {1, 6, 5}}};
    const std::array<std::array<int, 3>, 6> directions{
        {{0, 0, -1}, {0, 0, 1}, {0, -1, 0}, {0, 1, 0}, {-1, 0, 0}, {1, 0, 0}}};
    const auto occupied = [](int x, int y, int z) {
        return x >= 0 && x < 4 && y >= 0 && y < 4 && z == 0 && (y == 0 || x == 0 || x == 3);
    };

    // One cell is 2.5 cm wide. Translate by the analytic COM of their union,
    // rather than the bounding-box center, to match prepared body coordinates.
    std::map<std::array<int, 3>, std::size_t> vertex_ids;
    for (int x = 0; x < 4; ++x)
        for (int y = 0; y < 4; ++y) {
            if (!occupied(x, y, 0))
                continue;
            for (std::size_t k = 0; k < faces.size(); ++k) {
                const auto &d = directions[k / 2];
                if (occupied(x + d[0], y + d[1], d[2]))
                    continue;
                std::array<std::size_t, 3> triangle;
                for (int j = 0; j < 3; ++j) {
                    const auto &c = corners[faces[k][j]];
                    const std::array<int, 3> key{x + c[0], y + c[1], c[2]};
                    const auto [entry, added] = vertex_ids.emplace(key, vertex_ids.size());
                    if (added)
                        asset.physical.vertices.push_back(
                            0.025 * Vec3(key[0] - 2.0, key[1] - 1.7, key[2] - 0.5));
                    triangle[j] = entry->second;
                }
                asset.physical.triangles.push_back(triangle);
            }
        }
    prepare_mesh_geometry(asset);
    return asset;
}

/** The notch must remain outside although it lies inside the bounding box and
 * the convex hull. Also check exact surface points and reversed global winding.
 */
void concave_geometry_test() {
    auto asset = concave_prism();
    const Vec3 leg = 0.025 * Vec3(-1.5, 0.8, 0);
    const Vec3 notch = 0.025 * Vec3(0, 0.8, 0);
    check(std::abs(mesh_distance(asset, leg) + 0.0125) < 1e-14, "concave solid interior");
    check(std::abs(mesh_distance(asset, notch) - 0.025) < 1e-14, "notch is outside the solid");
    check(std::abs(mesh_distance(asset, Vec3::Zero()) - 0.0175) < 1e-14,
          "COM may lie outside a concave solid");
    for (const auto &v : asset.physical.vertices)
        check(mesh_distance(asset, v) == 0, "physical vertices have zero signed distance");

    // Broad rejection must preserve the exact comparison, including negative
    // thresholds (depth inside) and positive thresholds (initial clearance).
    for (int x = -3; x <= 3; ++x)
        for (int y = -3; y <= 3; ++y) {
            const Vec3 p(0.021 * x, 0.021 * y, 0.017);
            const double exact = mesh_distance(asset, p);
            for (double threshold : {-0.002, 0.0, 0.003, 0.02})
                check(mesh_distance_below(asset, p, threshold) == (exact < threshold),
                      "bounds rejection preserves distance comparisons");
        }

    // Rotating the object must preserve containment of both the leg and notch.
    ObjectConfig<3> object;
    object.asset = std::make_shared<MeshAsset>(asset);
    object.position = Vec3(0.1, 0.2, 0.3);
    object.orientation = Eigen::Quaterniond(Eigen::AngleAxisd(0.7, Vec3(1, 2, 3).normalized()));
    check(object_distance_below(Vec3(object.position + object.orientation * leg), object, 0),
          "rotated concave interior");
    check(!object_distance_below(Vec3(object.position + object.orientation * notch), object, 0),
          "rotated notch remains outside");

    auto open = asset;
    open.physical.triangles.pop_back();
    rejects([&] { prepare_mesh_geometry(open); }, "open physical surface rejected");
    auto inconsistent = asset;
    std::swap(inconsistent.physical.triangles[0][0], inconsistent.physical.triangles[0][1]);
    rejects([&] { prepare_mesh_geometry(inconsistent); }, "inconsistent triangle winding rejected");
    for (auto &face : asset.physical.triangles)
        std::swap(face[0], face[1]);
    prepare_mesh_geometry(asset);
    check(mesh_distance(asset, leg) < 0 && mesh_distance(asset, notch) > 0,
          "reversing the entire closed surface preserves containment");
}

/** Exercise configuration, sample ownership, density-independent V_b and fixed
 * stepping together. This does not claim physical validation of the wall model.
 */
void integration_test(const std::filesystem::path &root) {
    const auto config = Config<3>::load(root / "experiment.json");
    check(Config<3>::parse(config.json()).json() == config.json(), "config round trip");
    Simulation<3> sim(config);
    check(sim.particles().position.size() < config.lattice_size(), "solid excludes startup fluid");
    const auto &object = config.objects.front();
    for (const auto &point : sim.particles().position)
        check(object_distance(point, object) >= 0.5 * config.spacing, "initial physical clearance");
    const auto body = sim.rigid_bodies()[1];
    check(std::abs(body.mass - 0.9) < 1e-14, "density times physical volume");
    check((body.inertia - 900 * object.asset->reference_inertia).norm() < 1e-14,
          "full reference inertia scaled by density");

    // A different material changes mass/inertia, never geometric support weights.
    auto doubled = config;
    doubled.objects[0].density *= 2;
    Simulation<3> heavy(doubled);
    check(heavy.boundaries().volume == sim.boundaries().volume, "V_b independent of material");
    check(heavy.rigid_bodies()[1].mass == 2 * body.mass, "mass scales linearly");
    std::size_t sample = 0;
    for (std::size_t b = 0; b < sim.boundaries().position.size(); ++b)
        if (sim.boundaries().body_id[b] == 1) {
            check(sim.boundaries().local_position[b] == object.asset->samples[sample++],
                  "imported samples not inset/resampled again");
            check(sim.boundaries().volume[b] > 0, "positive runtime Akinci volume");
        }
    check(sample == 8, "all imported samples have object ownership");

    // Rotate a non-axis-aligned point into a new body pose and recover its distance.
    auto rotated = object;
    rotated.orientation = Eigen::Quaterniond(Eigen::AngleAxisd(0.4, Vec3::UnitY()));
    const Vec3 local(0.06, 0.06, 0);
    check(std::abs(object_distance(Vec3(rotated.position + rotated.orientation * local), rotated) -
                   mesh_distance(*object.asset, local)) < 1e-14,
          "oriented physical distance");
    sim.step();
    check(sim.rigid_bodies()[1].position == body.position &&
              sim.rigid_bodies()[1].orientation.coeffs() == body.orientation.coeffs(),
          "fixed body stays fixed under fluid reactions");
}

/** Dynamic pose/config replay must survive moving the recording and removing
 * its preparation cache. The recorded orientation stays in original asset axes.
 */
void recording_test(const std::filesystem::path &root) {
    auto config = Config<3>::load(root / "experiment.json");
    config.objects[0].motion = BodyMotion::Dynamic;
    config.objects[0].linear_velocity = Vec3(0.01, 0.02, -0.01);
    config.objects[0].angular_velocity = Vec3(0.2, 0.1, -0.3);
    Simulation<3> sim(config);
    {
        Recorder<3> recorder(root / "recording", sim);
        recorder.record(sim);
        sim.step();
        recorder.record(sim);
        recorder.finish(sim);
    }
    std::filesystem::rename(root / "recording", root / "moved");
    std::filesystem::rename(root / "asset", root / "unused_source");
    const auto replay = Config<3>::load(root / "moved/config.json");
    check(replay.objects[0].asset->samples == config.objects[0].asset->samples,
          "recorded asset independent of original cache");
    check(replay.objects.size() == 1, "recording retains the object definition");
    check(replay.objects[0].motion == BodyMotion::Dynamic, "recording retains dynamic motion");
    const auto frame = read_frame<3>(root / "moved/frames/frame_000000.csv", 0.0);
    check(frame.bodies.size() == 2 && frame.bodies[1].id == "cube", "recorded 3D body poses");
    const auto final = read_frame<3>(root / "moved/frames/frame_000001.csv", sim.time());
    check((final.bodies[1].position - sim.rigid_bodies()[1].position).norm() < 1e-14,
          "recorded final COM position");
    check((final.bodies[1].orientation.toRotationMatrix() -
           sim.rigid_bodies()[1].orientation.toRotationMatrix())
                  .norm() < 1e-14,
          "recorded final orientation in original asset frame");
}
} // namespace

int main() {
    const auto root = std::filesystem::temp_directory_path() /
                      ("apple_mesh_test_" +
                       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    try {
        const auto metadata = write_fixture(root / "asset");
        std::ofstream(root / "experiment.json") << scene().dump(2);
        const auto asset = load_mesh_asset(root / "asset/metadata.json");
        geometry_test(*asset);
        concave_geometry_test();
        integration_test(root);

        // Reject damaged assets, invalid physical properties and unsupported motion.
        auto bad = metadata;
        bad["inspection"]["mass_properties"]["inertia_reference_kg_m2"][0][0] = -1;
        std::ofstream(root / "asset/metadata.json") << bad.dump();
        rejects([&] { load_mesh_asset(root / "asset/metadata.json"); }, "invalid inertia rejected");
        std::ofstream(root / "asset/metadata.json") << metadata.dump();
        std::ofstream(root / "asset/samples.npz", std::ios::app) << "corruption";
        rejects([&] { load_mesh_asset(root / "asset/metadata.json"); }, "hash mismatch rejected");
        write_fixture(root / "asset");
        auto input = scene();
        input["scene"]["objects"][0]["motion"] = "dynamic";
        const auto dynamic = Config<3>::parse(input, root);
        check(dynamic.objects[0].motion == BodyMotion::Dynamic, "3D dynamic motion configured");
        check(Config<3>::parse(dynamic.json()).json() == dynamic.json(),
              "3D dynamic config round trip");
        input["scene"]["objects"][0]["motion"] = "static";
        input["scene"]["objects"][0]["linear_velocity"] = {1, 0, 0};
        rejects([&] { Config<3>::parse(input, root); }, "static 3D velocity rejected");
        input = scene();
        input["scene"]["objects"][0]["orientation"] = {2, 0, 0, 0};
        rejects([&] { Config<3>::parse(input, root); }, "nonunit quaternion rejected");
        recording_test(root);
        std::filesystem::remove_all(root);
        std::cout << "Fixed 3D mesh asset tests passed\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << " (fixture retained at " << root << ")\n";
        return 1;
    }
}
