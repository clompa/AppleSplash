#pragma once
#include "particles.h"
#include "solver_stats.h"
#include <array>

namespace apple {
struct Config;
/** Stationary wall samples and regular quadrature areas [m²], not Akinci weights. */
struct Boundaries {
    Positions position;
    std::vector<double> area;
};

/** Current tank approximation: thick SPH support plus finite, frictionless contact.
 * Persistent side labels resolve contact roundoff and allow spills above the rim.
 * Positions are never clipped. All contact work is accumulated in StepStats.
 */
class TankBoundaries {
  public:
    explicit TankBoundaries(const Config &config);
    void reset_contacts(std::size_t particle_count);
    const Boundaries &samples() const {
        return samples_;
    }
    /** Restrict swept crossings before advection, or inward velocity at contact afterward. */
    void constrain_velocity(Particles &particles, double dt, bool before_advection,
                            StepStats &stats);
    /** Inspect an actual displacement without changing position or velocity. */
    void check_crossing(std::size_t i, const Vec2 &previous, const Vec2 &next,
                        StepStats &stats) const;

  private:
    Box tank_;
    double spacing_, mass_;
    Boundaries samples_;
    std::vector<std::array<int, 3>> wall_side_;
};
} // namespace apple
