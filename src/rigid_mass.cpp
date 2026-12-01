#include "rigid_mass.h"
#include <cmath>
#include <stdexcept>

namespace apple {
MassProperties2D mass_properties(const ObjectConfig &object, double slice_depth) {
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

} // namespace apple
