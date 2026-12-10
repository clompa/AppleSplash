#pragma once
#include "types.h"

namespace apple {
template <int D> struct Config;
/** Initial cell-center exclusion only; never remove fluid during time integration.
 * The proposed clearance is half a fluid spacing outside the physical solid.
 */
bool initial_fluid_position_allowed(const Vec2 &position, const Config<2> &config);
/** Generate retained cell centers in the original row-major order. Requires valid config. */
Positions2 sample_initial_fluid(const Config<2> &config);
/** Count using the same traversal/predicate as generation; no separate geometry rule. */
std::size_t initial_fluid_count(const Config<2> &config);
} // namespace apple
