#pragma once
#include "object_config.h"

namespace apple {
/** Single-layer open tank in body-local coordinates; size and distances are metres.
 * The body origin is the tank's physical lower-left corner. offset places samples
 * inside the solid. Segments use uniform subdivisions no longer than max_spacing.
 * Bottom corners are shared once; side endpoints reach the physical rim height.
 */
Positions2 sample_tank_surface(const Vec2 &size, double max_spacing, double offset);
/** Uniform local circle ring at physical_radius-offset. The final angle is <2*pi,
 * so the first/last sample is never duplicated. Spacing is an arc-length target.
 */
Positions2 sample_circle_surface(double physical_radius, double max_spacing, double offset);
/** Inset four-edge perimeter, centered locally. Each corner occurs exactly once. */
Positions2 sample_rectangle_surface(const Vec2 &size, double max_spacing, double offset);
/** Body-local samples of a configured 2D object: its circle or rectangle surface. */
Positions2 sample_object_surface(const ObjectConfig<2> &object, double max_spacing, double offset);
} // namespace apple
