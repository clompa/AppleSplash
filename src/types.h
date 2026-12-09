#pragma once
#include <Eigen/Core>
#include <vector>

namespace apple {
/** Spatial dimension D is a compile-time parameter: 2 (planar slice) or 3.
 * Generic code is written with Vec<D>, Positions<D>, Box<D>. Code that exists only
 * in one dimension uses the short aliases (Vec2, Positions2, Box2, ...).
 * Vec<2> is exactly Eigen::Vector2d, so 2D arithmetic is unchanged by the template.
 */
template <int D> using Vec = Eigen::Matrix<double, D, 1>;
using Vec2 = Vec<2>;
using Vec3 = Vec<3>;

/** One position (or velocity) per particle/sample, indexed by stable ID. */
template <int D> using Positions = std::vector<Vec<D>>;
using Positions2 = Positions<2>;
using Positions3 = Positions<3>;

/**
 * @brief Axis-aligned scene bounds in metres, with inclusive containment.
 * Defaults are zero; scene defaults (e.g. the default tank) live in Config.
 */
template <int D> struct Box {
    Vec<D> min = Vec<D>::Zero();
    Vec<D> max = Vec<D>::Zero();

    /**
     * @brief Test whether a position lies inside or on the box.
     */
    bool contains(const Vec<D> &p) const {
        return (p.array() >= min.array()).all() && (p.array() <= max.array()).all();
    }
};
using Box2 = Box<2>;
using Box3 = Box<3>;

} // namespace apple
