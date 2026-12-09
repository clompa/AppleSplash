#pragma once
#include "object_config.h"

namespace apple {
/** Counterclockwise rigid rotation; angle is in radians. */
Vec2 rotate(const Vec2 &local, double angle);
/** Four physical corners, counterclockwise, centered on the local origin. */
Positions2 rectangle_corners(const Vec2 &size);
/** Signed distance to the physical solid: negative inside, positive outside. */
double object_distance(const Vec2 &point, const ObjectConfig &object);
/** Initial overlap with a finite wall segment; tangency is allowed. */
bool object_penetrates_segment(const ObjectConfig &object, const Vec2 &a, const Vec2 &b);
/** Physical outline in world coordinates, for viewing and geometry diagnostics. */
Positions2 body_outline(const RigidBody2D &body);
} // namespace apple
