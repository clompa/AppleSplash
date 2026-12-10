#include "rigid_mass.h"
#include "config.h"
#include <cmath>
#include <stdexcept>

namespace apple {
MassProperties2D mass_properties(const ObjectConfig<2> &object, double slice_depth) {
    double mass, inertia;
    if (object.shape == BodyShape::Circle) {
        // A disk extruded into a cylinder: M=rho*pi*r²*b, I=M*r²/2.
        mass = object.density * std::acos(-1.0) * object.radius * object.radius * slice_depth;
        inertia = 0.5 * mass * object.radius * object.radius;
    } else if (object.shape == BodyShape::Rectangle) {
        // Rotation is around the slice-normal axis through the rectangle's center.
        mass = object.density * object.size.x() * object.size.y() * slice_depth;
        inertia = mass * object.size.squaredNorm() / 12.0;
    } else {
        throw std::invalid_argument("Mass properties require a circle or rectangle");
    }
    return {mass, inertia};
}

RigidBody2D initial_body(const ObjectConfig<2> &object, const Config<2> &config) {
    RigidBody2D body;
    body.id = object.id;
    body.shape = object.shape;
    body.motion = object.motion;
    body.position = object.position;
    body.angle = object.angle;
    body.radius = object.radius;
    body.size = object.size;
    body.linear_velocity = object.linear_velocity;
    body.angular_velocity = object.angular_velocity;
    const auto properties = mass_properties(object, config.slice_depth);
    body.mass = properties.mass;
    body.inertia = properties.inertia;
    return body;
}


RigidBody3D initial_body(const ObjectConfig<3> &, const Config<3> &) {
    throw std::logic_error("initial_body: 3D objects are not implemented yet");
}
} // namespace apple
