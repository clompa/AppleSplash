#pragma once
#include "types.h"

namespace apple {
/** Single-layer open tank in body-local coordinates; size and distances are metres.
 * The body origin is the tank's physical lower-left corner. offset places samples
 * inside the solid. Segments use uniform subdivisions no longer than max_spacing.
 * Bottom corners are shared once; side endpoints reach the physical rim height.
 */
Positions sample_tank_surface(const Vec2 &size, double max_spacing, double offset);
} // namespace apple
