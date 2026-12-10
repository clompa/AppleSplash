#pragma once
#include "rigid_body.h"
#include <string>

namespace apple {
/** Initial physical definition of one static, prescribed or dynamic object, in D
 * dimensions. Like RigidBody<D>, the layout depends on D (an angle in 2D, a 3D
 * rotation later), so each dimension has its own definition.
 */
template <int D> struct ObjectConfig;

/** 2D object (circle or rectangle).
 * Position is its physical center [m], angle is counterclockwise [rad], and
 * density is material density [kg/m³], independent of Akinci support weights.
 * Static velocities must be zero; kinematic velocities remain constant in time.
 * Dynamic velocities are initial conditions, then respond to gravity and pressure.
 */
template <> struct ObjectConfig<2> {
    std::string id;
    Vec2 position{0.0, 0.0};
    double radius = 0.0, density = 0.0, angle = 0.0;
    Vec2 linear_velocity{0.0, 0.0};
    double angular_velocity = 0.0;
    BodyShape shape = BodyShape::Circle;
    BodyMotion motion = BodyMotion::Static;
    Vec2 size{0.0, 0.0}; // Full rectangle dimensions [m]; radius is circle-only.
};

/** 3D objects do not exist yet (they come with 3D rigid bodies). This empty
 * placeholder only lets a Config<3> hold its (always empty) object list.
 */
template <> struct ObjectConfig<3> {};
} // namespace apple
