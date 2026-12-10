#pragma once
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <cmath>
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

/** Angular quantities (angular velocity, angular impulse, torque) in D dimensions.
 * In 2D every rotation is about the one axis normal to the plane, so they are a
 * scalar (positive = counterclockwise). In 3D they are vectors (axis * magnitude).
 * Only D = 2 and D = 3 exist; any other D fails to compile here.
 */
template <int D> struct AngularType;
template <> struct AngularType<2> { using type = double; };
template <> struct AngularType<3> { using type = Vec3; };
template <int D> using Angular = typename AngularType<D>::type;

/** An exact zero angular quantity. Needed because a default-constructed Eigen
 * vector is NOT zero (its entries are uninitialized), unlike "double x{}". */
template <int D> Angular<D> zero_angular() {
    if constexpr (D == 2)
        return 0.0;
    else
        return Vec3::Zero();
}

/** Cross product r x J. 2D: the scalar z component (the planar "cross2"); 3D: a vector. */
inline double cross(const Vec2 &a, const Vec2 &b) {
    return a.x() * b.y() - a.y() * b.x();
}
inline Vec3 cross(const Vec3 &a, const Vec3 &b) {
    return a.cross(b);
}
/** omega x r for a planar angular velocity omega (about z): omega * (-r_y, r_x).
 * Used for rigid point velocities v = V + omega x r; in 3D cross(Vec3, Vec3) applies. */
inline Vec2 cross(double omega, const Vec2 &r) {
    return omega * Vec2(-r.y(), r.x());
}

/** Size of an angular quantity: |omega| in 2D, the vector norm in 3D. */
inline double magnitude(double angular) {
    return std::abs(angular);
}
inline double magnitude(const Vec3 &angular) {
    return angular.norm();
}

} // namespace apple
