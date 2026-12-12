#pragma once
#include "mesh_asset.h"

namespace apple {
/** Populate bounds and check nondegenerate triangles with closed, consistently
 * oriented edges. Full solid validation remains the preparation pipeline's job.
 */
void prepare_mesh_geometry(MeshAsset &asset);
/** Signed Euclidean distance to the PHYSICAL solid, in body coordinates.
 * Negative inside. Triangle distances give the magnitude; the winding number
 * gives the sign for closed convex or concave meshes. Surface distance is zero.
 */
double mesh_distance(const MeshAsset &asset, const Vec3 &local_point);
/** Exact distance < threshold predicate, with a bounding-box early rejection.
 * threshold=0 tests strict containment; positive thresholds add clearance.
 * Distant points need no triangles when only this comparison is required.
 */
bool mesh_distance_below(const MeshAsset &asset, const Vec3 &local_point, double threshold);
} // namespace apple
