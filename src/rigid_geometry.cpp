#include "rigid_geometry.h"
#include "mesh_geometry.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace apple {
Vec2 rotate(const Vec2 &local, double angle) {
    // Avoid changing the arithmetic of historical unrotated static scenes.
    if (angle == 0.0)
        return local;
    const double c = std::cos(angle), s = std::sin(angle);
    return {c * local.x() - s * local.y(), s * local.x() + c * local.y()};
}

Vec2 rotate_to_world(const RigidBody2D &body, const Vec2 &local) {
    return rotate(local, body.angle);
}

void advance_kinematic(RigidBody2D &body, const RigidBody2D &initial, double time) {
    body.position = initial.position + time * initial.linear_velocity;
    body.angle = initial.angle + time * initial.angular_velocity;
}

ObjectConfig<2> object_at_pose(ObjectConfig<2> object, const RigidBody2D &body) {
    object.position = body.position;
    object.angle = body.angle;
    return object;
}

Positions2 rectangle_corners(const Vec2 &size) {
    const Vec2 h = 0.5 * size;
    return {{-h.x(), -h.y()}, {h.x(), -h.y()}, {h.x(), h.y()}, {-h.x(), h.y()}};
}

double object_distance(const Vec2 &point, const ObjectConfig<2> &object) {
    const Vec2 local = rotate(point - object.position, -object.angle);
    if (object.shape == BodyShape::Circle)
        return local.norm() - object.radius;

    // Outside a rectangle, distance is to the closest face or corner. Inside,
    // the negative distance is to the closest face. This gives rounded clearance
    // around physical corners rather than excluding an oversized square region.
    const Vec2 q = local.cwiseAbs() - 0.5 * object.size;
    return q.cwiseMax(0.0).norm() + std::min(q.maxCoeff(), 0.0);
}

bool object_penetrates_segment(const ObjectConfig<2> &object, const Vec2 &a, const Vec2 &b) {
    if (object.shape == BodyShape::Circle) {
        const Vec2 edge = b - a;
        const double t = std::clamp((object.position - a).dot(edge) / edge.squaredNorm(), 0.0, 1.0);
        return (object.position - (a + t * edge)).norm() < object.radius;
    }

    // Transform the finite segment into the rectangle frame, then intersect its
    // parameter interval with the OPEN interior of each axis-aligned slab.
    const Vec2 start = rotate(a - object.position, -object.angle);
    const Vec2 delta = rotate(b - a, -object.angle);
    const Vec2 half = 0.5 * object.size;
    double enter = 0.0, leave = 1.0;
    for (int axis = 0; axis < 2; ++axis) {
        if (delta[axis] == 0.0) {
            if (std::abs(start[axis]) >= half[axis])
                return false;
            continue;
        }
        const double first = (-half[axis] - start[axis]) / delta[axis];
        const double last = (half[axis] - start[axis]) / delta[axis];
        enter = std::max(enter, std::min(first, last));
        leave = std::min(leave, std::max(first, last));
    }
    return enter < leave;
}

bool object_distance_below(const Vec2 &point, const ObjectConfig<2> &object, double threshold) {
    return object_distance(point, object) < threshold;
}

Positions2 body_outline(const RigidBody2D &body) {
    Positions2 local;
    if (body.shape == BodyShape::Rectangle) {
        local = rectangle_corners(body.size);
    } else {
        // The circle outline shows the physical radius, independently of samples.
        for (std::size_t k = 0; k < 128; ++k) {
            const double theta = 2.0 * std::acos(-1.0) * k / 128;
            local.emplace_back(body.radius * std::cos(theta), body.radius * std::sin(theta));
        }
    }
    for (auto &point : local)
        point = body.position + rotate(point, body.angle);
    return local;
}

Vec3 rotate_to_world(const RigidBody3D &body, const Vec3 &local) {
    // Like the 2D angle == 0 shortcut: an unrotated body (the tank) keeps exact coordinates.
    if (body.orientation.coeffs() == Eigen::Quaterniond::Identity().coeffs())
        return local;
    return body.orientation * local;
}
void advance_kinematic(RigidBody3D &body, const RigidBody3D &initial, double time) {
    body.position = initial.position + time * initial.linear_velocity;
    // Angular velocity is WORLD-frame: the accumulated rotation multiplies the
    // initial orientation on the LEFT. Evaluate absolute time to avoid drift.
    const double speed = initial.angular_velocity.norm();
    body.orientation = initial.orientation;
    if (speed > 0) {
        const Eigen::Quaterniond delta(Eigen::AngleAxisd(time * speed, initial.angular_velocity / speed));
        body.orientation = (delta * initial.orientation).normalized();
    }
}
ObjectConfig<3> object_at_pose(ObjectConfig<3> object, const RigidBody3D &body) {
    object.position = body.position;
    object.orientation = body.orientation;
    return object;
}
double object_distance(const Vec3 &point, const ObjectConfig<3> &object) {
    // R is orthogonal: inverse-rotate the query, preserving Euclidean distance.
    const Vec3 local = object.orientation.conjugate() * (point - object.position);
    return mesh_distance(*object.asset, local);
}
bool object_distance_below(const Vec3 &point, const ObjectConfig<3> &object, double threshold) {
    const Vec3 local = object.orientation.conjugate() * (point - object.position);
    return mesh_distance_below(*object.asset, local, threshold);
}
} // namespace apple
