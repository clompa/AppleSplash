#pragma once
#include "kernel.h"

namespace apple {
/** Akinci 2012, Eq. 4: V_b = 1 / sum_k W(x_b-x_k), including self.
 * Generic in D. With W_2D [1/m²] the result is an effective AREA [m²] (times slice
 * depth gives an extruded volume); with W_3D [1/m³] it is a true volume [m³].
 * It represents kernel support, not a rigid body's physical mass or material.
 * All supplied boundary samples participate, including nearby other bodies;
 * fluid samples must never be included. Recompute if relative geometry changes.
 */
template <int D>
std::vector<double> compute_boundary_volumes(const Positions<D> &positions,
                                             const CubicSpline<D> &kernel);
} // namespace apple
