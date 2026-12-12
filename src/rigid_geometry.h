#pragma once
#include "object_config.h"

namespace apple {
/** Rigid-shape geometry, overloaded on 2D analytic and 3D mesh argument types. */

/** Counterclockwise rigid rotation; angle is in radians. */
Vec2 rotate(const Vec2 &local, double angle);
/** Body-local vector (e.g. sample offset) rotated into world orientation. */
Vec2 rotate_to_world(const RigidBody2D &body, const Vec2 &local);
/** Prescribed (kinematic) pose at absolute time: initial pose + time * velocities. */
void advance_kinematic(RigidBody2D &body, const RigidBody2D &initial, double time);
/** The configured object moved to a body's current pose (shape data unchanged). */
ObjectConfig<2> object_at_pose(ObjectConfig<2> object, const RigidBody2D &body);
/** Four physical corners, counterclockwise, centered on the local origin. */
Positions2 rectangle_corners(const Vec2 &size);
/** Signed distance to the physical solid: negative inside, positive outside. */
double object_distance(const Vec2 &point, const ObjectConfig<2> &object);
/** Distance comparison for containment (threshold=0) or initial clearance.
 * 3D can reject distant points using bounds before querying the triangle mesh.
 */
bool object_distance_below(const Vec2 &point, const ObjectConfig<2> &object, double threshold);
/** Initial overlap with a finite wall segment; tangency is allowed. */
bool object_penetrates_segment(const ObjectConfig<2> &object, const Vec2 &a, const Vec2 &b);
/** Physical outline in world coordinates, for viewing and geometry diagnostics. */
Positions2 body_outline(const RigidBody2D &body);

/** 3D mesh helpers use physical triangles and the original asset's COM axes.
 * Prescribed orientation uses constant world-frame angular velocity. */
Vec3 rotate_to_world(const RigidBody3D &body, const Vec3 &local);
void advance_kinematic(RigidBody3D &body, const RigidBody3D &initial, double time);
ObjectConfig<3> object_at_pose(ObjectConfig<3> object, const RigidBody3D &body);
double object_distance(const Vec3 &point, const ObjectConfig<3> &object);
bool object_distance_below(const Vec3 &point, const ObjectConfig<3> &object, double threshold);
} // namespace apple
