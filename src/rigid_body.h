#pragma once
#include "types.h"
#include <string>

namespace apple {
/** Only dynamic bodies respond to gravity and fluid impulses. */
enum class BodyMotion { Static, Kinematic, Dynamic };
enum class BodyShape { Tank, Circle, Rectangle };

/** One spelling shared by config serialization, metadata and viewer labels. */
inline const char *motion_name(BodyMotion motion) {
    switch (motion) {
    case BodyMotion::Static: return "static";
    case BodyMotion::Kinematic: return "kinematic";
    case BodyMotion::Dynamic: return "dynamic";
    }
    return "unknown";
}

/** Rigid-body snapshot in D dimensions. The layout depends on D (orientation is an
 * angle in 2D but a rotation in 3D), so each dimension has its own definition
 * (an "explicit specialization"). Generic code only uses the members both share:
 * position, motion, shape, id, radius, size, linear_velocity, angular_velocity
 * (an Angular<D>), mass. RigidBody<3> is defined when 3D bodies are added.
 */
template <int D> struct RigidBody;

/** Engine-independent 2D rigid snapshot (Bullet owns physical state at runtime).
 * A body ID is its stable index in the owning body array.
 * position is the world location of the local origin [m], not necessarily a
 * center of mass. angle is the counterclockwise orientation [rad].
 * Circle/rectangle origins are their centers of mass. The static tank uses its
 * lower-left corner as origin and has no finite physical mass/inertia here.
 */
template <> struct RigidBody<2> {
    Vec2 position{0.0, 0.0};
    double angle = 0.0;
    BodyMotion motion = BodyMotion::Static;
    std::string id = "tank";
    BodyShape shape = BodyShape::Tank;
    double radius = 0.0; // Physical circle radius [m]; unused for the tank assembly.
    Vec2 size{0.0, 0.0}; // Full physical width/height [m], for rectangles only.
    Vec2 linear_velocity{0.0, 0.0};
    double angular_velocity = 0.0; // Counterclockwise [rad/s].
    double mass = 0.0, inertia = 0.0; // [kg], [kg*m²]; derived from PHYSICAL geometry.
};
using RigidBody2D = RigidBody<2>;

/** 3D rigid snapshot. Same conventions as 2D (y up; position is the world location
 * of the local origin; the tank uses its lower corner tank.min). Orientation is a unit
 * quaternion rotating body-local vectors into the world frame (identity = unrotated).
 * Angular velocity is a world-frame vector [rad/s]; inertia is the body-frame tensor
 * about the center of mass [kg*m²] (world tensor = R * inertia * R^T).
 * For now only the static tank uses it; 3D objects come with 3D rigid dynamics.
 */
template <> struct RigidBody<3> {
    Vec3 position = Vec3::Zero();
    Eigen::Quaterniond orientation = Eigen::Quaterniond::Identity();
    BodyMotion motion = BodyMotion::Static;
    std::string id = "tank";
    BodyShape shape = BodyShape::Tank;
    double radius = 0.0;          // Physical sphere radius [m]; unused for the tank.
    Vec3 size = Vec3::Zero();     // Full box dimensions [m], for boxes only.
    Vec3 linear_velocity = Vec3::Zero();
    Vec3 angular_velocity = Vec3::Zero();
    double mass = 0.0;
    Eigen::Matrix3d inertia = Eigen::Matrix3d::Zero();
};
using RigidBody3D = RigidBody<3>;
} // namespace apple
