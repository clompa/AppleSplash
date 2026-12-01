#pragma once
#include "object_config.h"

namespace apple {
struct MassProperties2D { double mass, inertia; };
/** Uniform solid extruded through slice_depth [m]; Akinci weights are NOT mass. */
MassProperties2D mass_properties(const ObjectConfig &object, double slice_depth);
} // namespace apple
