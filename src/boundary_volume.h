#pragma once
#include "kernel.h"

namespace apple {
/** Akinci 2012, Eq. 4: V_b = 1 / sum_k W(x_b-x_k), including self.
 * We retain the paper's name "volume", but with W_2D [1/m²] the result is an
 * effective AREA [m²]. Multiplication by slice depth gives an extruded volume.
 * It represents kernel support, not a rigid body's physical mass or material.
 * All supplied boundary samples participate, including nearby other bodies;
 * fluid samples must never be included. Recompute if relative geometry changes.
 */
std::vector<double> compute_boundary_volumes(const Positions2 &positions,
                                            const CubicSpline2D &kernel);
} // namespace apple
