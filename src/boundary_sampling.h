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

/** Single-layer open 3D tank (y up): the floor plus the x-min, x-max, z-min and z-max
 * walls, offset outward by "offset" into the solid, in body-local coordinates (origin
 * = tank.min). All faces share one grid per axis: [-offset, size + offset] in x and z,
 * [-offset, size.y] in y, each with ceil(length / max_spacing) equal intervals and the
 * exact end coordinate. Every edge/corner point is stored once. Order: floor (x fastest,
 * then z); x-min wall; x-max wall; z-min wall; z-max wall (walls from the second y level
 * up). Its z = const slices reproduce the 2D layout.
 */
Positions3 sample_tank_surface(const Vec3 &size, double max_spacing, double offset);
/** Copy prepared 3D local samples without applying the tank offset/spacing. */
Positions3 sample_object_surface(const ObjectConfig<3> &object, double max_spacing, double offset);
} // namespace apple
