#include "mesh_display.h"
#include "polyscope/point_cloud.h"
#include "polyscope/surface_mesh.h"
#include <stdexcept>

namespace {
/** Transform immutable asset coordinates using the displayed body's COM pose. */
apple::Positions3 world_points(const apple::Positions3 &local, const apple::RigidBody3D &body) {
    apple::Positions3 world;
    world.reserve(local.size());
    for (const auto &point : local)
        world.push_back(body.position + body.orientation * point);
    return world;
}

/** Updating existing structures preserves visibility choices during playback. */
void surface(const std::string &name, const apple::MeshSurface &mesh,
             const apple::RigidBody3D &body, bool physical) {
    const auto vertices = world_points(mesh.vertices, body);
    if (polyscope::hasSurfaceMesh(name)) {
        polyscope::getSurfaceMesh(name)->updateVertexPositions(vertices);
        return;
    }
    auto *display = polyscope::registerSurfaceMesh(name, vertices, mesh.triangles);
    display->setSmoothShade(false);
    display->setEdgeWidth(physical ? 1.0 : 0.3);
    display->setSurfaceColor(physical ? glm::vec3(0.9f, 0.5f, 0.1f) : glm::vec3(0.2f, 0.75f, 0.4f));
    display->setEnabled(physical);
}
} // namespace

void display_mesh_objects(const apple::Simulation<3> &simulation, const apple::Frame<3> &frame) {
    const auto &objects = simulation.config().objects;
    const auto &bodies = frame.bodies.empty() ? simulation.rigid_bodies() : frame.bodies;
    if (bodies.size() != objects.size() + 1)
        throw std::runtime_error("Displayed 3D body count disagrees with scene");

    // These representations have different meanings: only the physical mesh
    // defines the solid; the inset and points explain its numerical SPH support.
    for (std::size_t index = 0; index < objects.size(); ++index) {
        const auto &object = objects[index];
        const auto &body = bodies[index + 1]; // Body zero is the tank.
        if (body.id != object.id)
            throw std::runtime_error("Displayed 3D body ID disagrees with scene");
        surface(object.id + " physical mesh", object.asset->physical, body, true);
        surface(object.id + " inset mesh", object.asset->inset, body, false);

        // The prepared sample spacing controls display radius, independently of
        // fluid resolution and the tank's separately sampled boundary spacing.
        const auto name = object.id + " boundary samples";
        const auto points = world_points(object.asset->samples, body);
        if (polyscope::hasPointCloud(name)) {
            polyscope::getPointCloud(name)->updatePointPositions(points);
        } else {
            auto *cloud = polyscope::registerPointCloud(name, points);
            cloud->setPointRadius(0.25 * object.asset->sample_spacing, false);
            cloud->setPointColor({0.6f, 0.6f, 0.6f});
            cloud->setEnabled(false);
        }
    }
}
