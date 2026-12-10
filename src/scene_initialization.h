#pragma once
#include "types.h"

namespace apple {
template <int D> struct Config;
/** Initial cell-center exclusion only; never remove fluid during time integration.
 * The proposed clearance is half a fluid spacing outside the physical solid.
 */
template <int D>
bool initial_fluid_position_allowed(const Vec<D> &position, const Config<D> &config);
/** Generate retained cell centers with x fastest, then y, then z (in 2D the original
 * row-major order). Requires valid config. */
template <int D> Positions<D> sample_initial_fluid(const Config<D> &config);
/** Count using the same traversal/predicate as generation; no separate geometry rule. */
template <int D> std::size_t initial_fluid_count(const Config<D> &config);
} // namespace apple
