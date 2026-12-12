#include "mesh_geometry.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>

namespace apple {
namespace {
/** Closest point on a filled triangle by its vertex, edge and face regions.
 * Dot products use coordinates relative to the triangle, in metres.
 */
Vec3 closest_triangle(const Vec3 &p, const Vec3 &a, const Vec3 &b, const Vec3 &c) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const double d1 = ab.dot(ap), d2 = ac.dot(ap);
    if (d1 <= 0 && d2 <= 0)
        return a;
    const Vec3 bp = p - b;
    const double d3 = ab.dot(bp), d4 = ac.dot(bp);
    if (d3 >= 0 && d4 <= d3)
        return b;
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0)
        return a + (d1 / (d1 - d3)) * ab;

    // Test the remaining vertex/edge regions before using face barycentrics.
    const Vec3 cp = p - c;
    const double d5 = ab.dot(cp), d6 = ac.dot(cp);
    if (d6 >= 0 && d5 <= d6)
        return c;
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0)
        return a + (d2 / (d2 - d6)) * ac;
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0)
        return b + ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (c - b);
    const double denominator = va + vb + vc;
    return a + (vb / denominator) * ab + (vc / denominator) * ac;
}

/** Signed solid angle subtended by one oriented triangle at p, in steradians.
 * Unit directions make the atan2 expression independent of geometry scale.
 * Called only off the surface, so no vertex direction has zero length.
 */
double triangle_solid_angle(const Vec3 &p, const Vec3 &a, const Vec3 &b, const Vec3 &c) {
    const Vec3 u = (a - p).normalized();
    const Vec3 v = (b - p).normalized();
    const Vec3 w = (c - p).normalized();
    return 2.0 * std::atan2(u.dot(v.cross(w)), 1.0 + u.dot(v) + v.dot(w) + w.dot(u));
}

/** A closed surface wraps around an interior point once: w = sum(Omega)/(4*pi).
 * Outside it wraps zero times, including in a concavity inside the mesh bounds.
 * abs(w)>1/2 also works if the whole surface's orientation is reversed.
 * Method: https://igl.ethz.ch/projects/winding-number/
 */
bool winding_contains(const MeshAsset &asset, const Vec3 &p) {
    double angle_sum = 0.0;
    for (const auto &f : asset.physical.triangles) {
        const auto &vertices = asset.physical.vertices;
        angle_sum += triangle_solid_angle(p, vertices[f[0]], vertices[f[1]], vertices[f[2]]);
    }
    return std::abs(angle_sum) > 2.0 * std::acos(-1.0);
}
} // namespace

void prepare_mesh_geometry(MeshAsset &asset) {
    const auto &mesh = asset.physical;
    if (mesh.vertices.empty() || mesh.triangles.empty())
        throw std::runtime_error("Physical mesh is empty");
    asset.bounds = {mesh.vertices.front(), mesh.vertices.front()};
    for (const auto &x : mesh.vertices) {
        if (!x.allFinite())
            throw std::runtime_error("Non-finite physical mesh vertex");
        asset.bounds.min = asset.bounds.min.cwiseMin(x);
        asset.bounds.max = asset.bounds.max.cwiseMax(x);
    }
    const double scale = (asset.bounds.max - asset.bounds.min).maxCoeff();
    if (!(scale > 0))
        throw std::runtime_error("Physical mesh has no extent");
    // Each undirected edge needs two oppositely directed occurrences. This checks
    // local closure/orientation without making any convexity or COM-inside assumption.
    struct EdgeUse {
        unsigned count = 0;
        int balance = 0;
    };
    std::map<std::array<std::size_t, 2>, EdgeUse> edges;
    for (const auto &f : mesh.triangles) {
        for (auto index : f)
            if (index >= mesh.vertices.size())
                throw std::runtime_error("Physical triangle index outside vertex array");
        const Vec3 &a = mesh.vertices[f[0]], &b = mesh.vertices[f[1]], &c = mesh.vertices[f[2]];
        if ((b - a).cross(c - a).norm() <= 1e-14 * scale * scale)
            throw std::runtime_error("Degenerate physical triangle");
        for (int k = 0; k < 3; ++k) {
            const auto start = f[k], end = f[(k + 1) % 3];
            auto &edge = edges[{std::min(start, end), std::max(start, end)}];
            ++edge.count;
            edge.balance += start < end ? 1 : -1;
        }
    }
    for (const auto &entry : edges)
        if (entry.second.count != 2 || entry.second.balance != 0)
            throw std::runtime_error("Physical mesh must be closed and consistently oriented");
}

double mesh_distance(const MeshAsset &asset, const Vec3 &p) {
    const auto &mesh = asset.physical;
    // Keep the Euclidean magnitude from physical triangles. The inset surface and
    // Akinci sample positions never participate in physical containment queries.
    double squared_distance = std::numeric_limits<double>::infinity();
    for (std::size_t k = 0; k < mesh.triangles.size(); ++k) {
        const auto &f = mesh.triangles[k];
        const Vec3 &a = mesh.vertices[f[0]], &b = mesh.vertices[f[1]], &c = mesh.vertices[f[2]];
        squared_distance =
            std::min(squared_distance, (p - closest_triangle(p, a, b, c)).squaredNorm());
    }
    const double distance = std::sqrt(squared_distance);
    // A surface point has zero signed distance; do not evaluate its singular
    // solid angle. Outside the mesh bounds, the sign is known to be positive.
    if (distance == 0.0 || !asset.bounds.contains(p))
        return distance;
    return winding_contains(asset, p) ? -distance : distance;
}

bool mesh_distance_below(const MeshAsset &asset, const Vec3 &p, double threshold) {
    // Distance to the enclosing box is a lower bound on distance to the solid.
    // Reject only outside the box: concave solids need the winding test inside it.
    if (!asset.bounds.contains(p)) {
        const Vec3 gap = (asset.bounds.min - p).cwiseMax(p - asset.bounds.max).cwiseMax(0.0);
        if (gap.norm() >= threshold)
            return false;
    }
    return mesh_distance(asset, p) < threshold;
}
} // namespace apple
