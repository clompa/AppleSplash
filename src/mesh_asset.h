#pragma once
#include "types.h"
#include <array>
#include <filesystem>
#include <memory>
#include <string>

namespace apple {
/** Triangle geometry in metres, in the prepared physical body's COM frame. */
struct MeshSurface {
    Positions3 vertices;
    std::vector<std::array<std::size_t, 3>> triangles;
};

/** Immutable prepared geometry shared by config, initialization and display.
 * Akinci V_b is deliberately absent: it is computed from runtime neighborhoods.
 * The physical mesh may be concave; preparation must accept it as a closed solid.
 */
struct MeshAsset {
    std::filesystem::path metadata_path;
    std::string preparation_id;
    std::string metadata_sha256; // Detect cache edits between loading and recording.
    MeshSurface physical, inset;
    Positions3 samples;
    Box3 bounds;
    double reference_density = 0, reference_mass = 0, physical_volume = 0;
    double sample_spacing = 0, inward_offset = 0;
    Eigen::Matrix3d reference_inertia = Eigen::Matrix3d::Zero();
};

/** Validate the accepted schema, file hashes, frames and physical properties;
 * parse the prepared OBJ/CSV files once. Throws with context on invalid input.
 */
std::shared_ptr<const MeshAsset> load_mesh_asset(const std::filesystem::path &metadata);
/** Copy one complete, verified prepared asset into a NEW recording location.
 * Returns the copied metadata path. The source cache is never modified.
 */
std::filesystem::path copy_mesh_asset(const MeshAsset &asset,
                                      const std::filesystem::path &directory);
} // namespace apple
