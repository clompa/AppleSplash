#pragma once
#include "config.h"
#include "particles.h"

namespace apple {
/** Physical water only: no body state, clock, pressure history or cached neighbors.
 * Loading starts a NEW simulation. Matching tank/material/discretization is required.
 * Version 1 retains every initial particle; states with outflow are not supported.
 */
template <int D>
Particles<D> read_water_state(const std::filesystem::path &path, const Config<D> &config);

/** Save one water-only state. The caller must check successful completion/no outflow.
 * Refuses to overwrite an existing file. source_time is descriptive, never restored.
 */
template <int D>
void write_water_state(const std::filesystem::path &path, const Config<D> &config,
                       const Particles<D> &particles, double source_time);
} // namespace apple
