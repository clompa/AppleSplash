#pragma once
#include <Eigen/Core>
#include <vector>

namespace apple {
using Vec2 = Eigen::Vector2d;
using Positions = std::vector<Vec2>;

/**
 * @brief Axis-aligned scene bounds in metres, with inclusive containment.
 */
struct Box {
    Vec2 min{0.0, 0.0};
    Vec2 max{2.0, 1.0};

    /**
     * @brief Test whether a position lies inside or on the box.
     */
    bool contains(const Vec2 &p) const {
        return (p.array() >= min.array()).all() && (p.array() <= max.array()).all();
    }
};

} // namespace apple
