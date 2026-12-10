#pragma once
#include "object_config.h"

namespace apple {
template <int D> struct Config;
struct MassProperties2D { double mass, inertia; };
/** Uniform solid extruded through slice_depth [m]; Akinci weights are NOT mass. */
MassProperties2D mass_properties(const ObjectConfig<2> &object, double slice_depth);
/** Initial 2D rigid body for a configured object: pose, velocities, shape and
 * physical mass/inertia (extruded through the configured slice depth). */
RigidBody2D initial_body(const ObjectConfig<2> &object, const Config<2> &config);
/** 3D: throws std::logic_error (Config<3> rejects objects until 3D objects exist). */
RigidBody3D initial_body(const ObjectConfig<3> &object, const Config<3> &config);
} // namespace apple
