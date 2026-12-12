#include "mesh_asset.h"
#include "mesh_geometry.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <nlohmann/json.hpp>
#include <openssl/evp.h>
#include <sstream>
#include <stdexcept>

namespace apple {
namespace {
using Json = nlohmann::json;
const std::array<const char *, 4> files{
    {"physical_mesh.obj", "inset_mesh.obj", "samples.csv", "samples.npz"}};
void require(bool condition, const std::string &message) {
    if (!condition)
        throw std::runtime_error(message);
}
Json read_json(const std::filesystem::path &path) {
    std::ifstream in(path);
    require(bool(in), "Cannot read mesh metadata: " + path.string());
    Json j;
    in >> j;
    return j;
}

/** Stream SHA256 using the system crypto library; do not implement cryptography
 * or invoke shell utilities from the simulator. Bound file size before reading.
 */
std::string digest(const std::filesystem::path &path) {
    require(std::filesystem::is_regular_file(path) &&
                std::filesystem::file_size(path) <= 128 * 1024 * 1024,
            "Missing or oversized prepared file: " + path.string());
    std::ifstream in(path, std::ios::binary);
    require(bool(in), "Cannot read prepared file: " + path.string());
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> context(EVP_MD_CTX_new(),
                                                                    EVP_MD_CTX_free);
    require(context && EVP_DigestInit_ex(context.get(), EVP_sha256(), nullptr) == 1,
            "SHA256 initialization failed");
    // Hash in bounded chunks, then encode the resulting bytes as lowercase hex.
    std::array<char, 16384> buffer;
    while (in.read(buffer.data(), buffer.size()) || in.gcount())
        require(EVP_DigestUpdate(context.get(), buffer.data(), in.gcount()) == 1,
                "SHA256 update failed");
    require(in.eof(), "Prepared file read failed");
    std::array<unsigned char, EVP_MAX_MD_SIZE> result;
    unsigned length = 0;
    require(EVP_DigestFinal_ex(context.get(), result.data(), &length) == 1,
            "SHA256 finalization failed");
    std::ostringstream hex;
    for (unsigned i = 0; i < length; ++i)
        hex << std::hex << std::setw(2) << std::setfill('0') << unsigned(result[i]);
    return hex.str();
}

/** Parse the deliberately small prepared OBJ dialect: finite v and triangular f.
 * Arbitrary source OBJ/material processing belongs to offline mesh preparation.
 */
MeshSurface read_surface(const std::filesystem::path &path) {
    std::ifstream in(path);
    MeshSurface mesh;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream row(line);
        std::string kind, extra;
        if (!(row >> kind) || kind[0] == '#')
            continue;
        if (kind == "v") {
            Vec3 x;
            require(bool(row >> x.x() >> x.y() >> x.z()) && x.allFinite() && !(row >> extra),
                    "Invalid prepared OBJ vertex");
            mesh.vertices.push_back(x);
        } else if (kind == "f") {
            // Prepared OBJ indices are positive and one-based. Resolve their
            // bounds after reading; a face may appear before its vertices.
            std::array<std::size_t, 3> face;
            for (auto &index : face) {
                long long value;
                require(bool(row >> value) && value > 0,
                        "Prepared OBJ needs positive triangle indices");
                index = static_cast<std::size_t>(value - 1);
            }
            require(!(row >> extra), "Prepared OBJ must contain triangles only");
            mesh.triangles.push_back(face);
        } else {
            throw std::runtime_error("Unsupported prepared OBJ record: " + kind);
        }
        require(mesh.vertices.size() <= 1000000 && mesh.triangles.size() <= 2000000,
                "Prepared mesh exceeds allocation limit");
    }
    require(!mesh.vertices.empty() && !mesh.triangles.empty(), "Prepared mesh is empty");
    for (const auto &face : mesh.triangles)
        for (auto index : face)
            require(index < mesh.vertices.size(), "Prepared OBJ index outside vertex array");
    return mesh;
}

/** Read stable sample IDs and body-local metre positions, not NPZ internals. */
Positions3 read_samples(const std::filesystem::path &path) {
    std::ifstream in(path);
    std::string line;
    require(bool(std::getline(in, line)) && line == "sample_id,x_m,y_m,z_m",
            "Unexpected prepared sample CSV header");
    Positions3 points;
    while (std::getline(in, line)) {
        std::replace(line.begin(), line.end(), ',', ' ');
        std::istringstream row(line);
        std::size_t id;
        Vec3 p;
        std::string extra;
        require(bool(row >> id >> p.x() >> p.y() >> p.z()) && id == points.size() &&
                    p.allFinite() && !(row >> extra),
                "Invalid or nonsequential prepared sample");
        points.push_back(p);
        require(points.size() <= 1000000, "Too many prepared samples");
    }
    require(!points.empty(), "Prepared samples are empty");
    return points;
}

/** Read the physical COM tensor at its stated reference density. Validate again
 * at the C++ boundary; never turn invalid/missing properties into guessed masses.
 */
void read_properties(const Json &j, MeshAsset &asset) {
    require(j.at("model") == "uniform_density_solid" &&
                j.at("source_geometry") == "physical_mesh" && j.at("frame") == "body_com" &&
                j.at("inertia_about") == "physical_center_of_mass",
            "Unsupported prepared mass-property convention");
    asset.reference_density = j.at("reference_density_kg_m3");
    asset.reference_mass = j.at("mass_reference_kg");
    asset.physical_volume = j.at("volume_m3");
    for (double x : {asset.reference_density, asset.reference_mass, asset.physical_volume})
        require(std::isfinite(x) && x > 0,
                "Physical volume/reference mass/density must be positive");
    require(std::abs(asset.reference_mass - asset.reference_density * asset.physical_volume) <=
                1e-10 * asset.reference_mass,
            "Reference mass disagrees with density times volume");

    // Matrix dimensions and symmetry are explicit; off-diagonal terms are kept.
    const auto &tensor = j.at("inertia_reference_kg_m2");
    require(tensor.is_array() && tensor.size() == 3, "Inertia must be 3 by 3");
    for (int i = 0; i < 3; ++i) {
        require(tensor[i].is_array() && tensor[i].size() == 3, "Inertia must be 3 by 3");
        for (int k = 0; k < 3; ++k)
            asset.reference_inertia(i, k) = tensor[i][k];
    }
    // Physical principal moments are positive and satisfy the triangle inequality.
    const auto &I = asset.reference_inertia;
    require(I.allFinite(), "Inertia must be finite");
    const double tolerance = 1e-10 * I.cwiseAbs().maxCoeff();
    require((I - I.transpose()).cwiseAbs().maxCoeff() <= tolerance, "Inertia must be symmetric");
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eigen(I);
    require(eigen.info() == Eigen::Success && eigen.eigenvalues()[0] > 0 &&
                eigen.eigenvalues()[2] <=
                    eigen.eigenvalues()[0] + eigen.eigenvalues()[1] + tolerance,
            "Inertia principal moments are not physically valid");
}
} // namespace

std::shared_ptr<const MeshAsset> load_mesh_asset(const std::filesystem::path &metadata) {
    auto asset = std::make_shared<MeshAsset>();
    asset->metadata_path = std::filesystem::absolute(metadata).lexically_normal();
    asset->metadata_sha256 = digest(asset->metadata_path);
    const auto j = read_json(asset->metadata_path);
    require(j.at("schema_version") == 1 && j.at("stage") == "boundary_samples" &&
                j.at("status") == "completed" &&
                j.at("sampling").at("sampling_checks_passed") == true &&
                j.at("inspection").at("solid_checks_passed") == true &&
                j.at("inset").at("inset_checks_passed") == true,
            "Mesh asset is not an accepted sampled solid");
    require(j.at("sampling").at("coordinate_units") == "m" &&
                j.at("sampling").at("up_axis") == "y" &&
                j.at("sampling").at("frame") == "physical_body_com" &&
                j.at("inspection").at("coordinate_units") == "m" &&
                j.at("inspection").at("frame") == "body_com",
            "Mesh asset must use metre positions in the physical COM frame, y up");

    // Verify every referenced exported file, including arrays we do not parse.
    // Fixed filenames prevent metadata from redirecting the loader outside its asset.
    const auto root = asset->metadata_path.parent_path();
    for (auto name : files)
        require(digest(root / name) == j.at("file_sha256").at(name).get<std::string>(),
                "Prepared asset hash mismatch: " + std::string(name));
    asset->preparation_id = j.at("preparation_id").get<std::string>();
    require(asset->preparation_id.size() == 64 &&
                asset->preparation_id.find_first_not_of("0123456789abcdef") == std::string::npos,
            "Invalid preparation ID");

    // Keep the three representations distinct: physical surface for geometry,
    // inset surface for inspection, sample positions for fluid operators.
    asset->physical = read_surface(root / "physical_mesh.obj");
    asset->inset = read_surface(root / "inset_mesh.obj");
    asset->samples = read_samples(root / "samples.csv");
    require(asset->samples.size() == j.at("sampling").at("sample_count").get<std::size_t>(),
            "Sample count disagrees with metadata");
    asset->sample_spacing = j.at("sampling").at("target_spacing_m");
    asset->inward_offset = j.at("sampling").at("inward_offset_m");
    require(std::isfinite(asset->sample_spacing) && asset->sample_spacing > 0 &&
                std::isfinite(asset->inward_offset) && asset->inward_offset > 0,
            "Invalid prepared spacing/inset");

    // The physical mesh defines containment; the inset mesh only displays where
    // the samples were placed. It is never recentered or offset a second time.
    require(asset->physical.vertices.size() <= 10000 && asset->physical.triangles.size() <= 20000,
            "Physical mesh exceeds the runtime's size limit");
    prepare_mesh_geometry(*asset);
    read_properties(j.at("inspection").at("mass_properties"), *asset);
    const double scale = (asset->bounds.max - asset->bounds.min).maxCoeff();
    const auto &com = j.at("inspection").at("mass_properties").at("center_of_mass_m");
    require(com.is_array() && com.size() == 3, "COM must have three coordinates");
    Vec3 center(com[0].get<double>(), com[1].get<double>(), com[2].get<double>());
    require(center.allFinite() && center.norm() <= 1e-9 * scale,
            "Mesh asset must already be centered at physical COM");
    return asset;
}

std::filesystem::path copy_mesh_asset(const MeshAsset &asset,
                                      const std::filesystem::path &directory) {
    require(std::filesystem::create_directories(directory),
            "Recording asset directory already exists");
    const auto source = asset.metadata_path.parent_path();
    for (auto name : files)
        std::filesystem::copy_file(source / name, directory / name);
    std::filesystem::copy_file(asset.metadata_path, directory / "metadata.json");
    // Catch cache mutation since config loading instead of freezing a mismatched
    // sample/mesh pair. Reload also verifies that copied assets are self-contained.
    const auto copy = load_mesh_asset(directory / "metadata.json");
    require(copy->metadata_sha256 == asset.metadata_sha256,
            "Prepared asset metadata changed during recording");
    return copy->metadata_path;
}
} // namespace apple
