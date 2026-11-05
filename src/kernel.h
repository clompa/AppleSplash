#pragma once
#include "config.h"
#include <cmath>

namespace apple {
// W = 10/(7*pi*h^2) f(r/h), h = full_support_radius/2.
class CubicSpline2D {
  public:
    explicit CubicSpline2D(double radius)
        : radius_(radius), h_(radius / 2.0), scale_(10.0 / (7.0 * std::acos(-1.0) * h_ * h_)) {}
    double radius() const {
        return radius_;
    }
    double value(double r) const {
        const double q = std::abs(r) / h_;
        if (q >= 2.0)
            return 0.0;
        if (q < 1.0)
            return scale_ * (1.0 - 1.5 * q * q + 0.75 * q * q * q);
        return scale_ * 0.25 * std::pow(2.0 - q, 3);
    }
    Vec2 gradient(const Vec2 &displacement) const {
        const double r = displacement.norm(), q = r / h_;
        if (r == 0.0 || q >= 2.0)
            return Vec2::Zero();
        const double df = q < 1.0 ? -3.0 * q + 2.25 * q * q : -0.75 * (2.0 - q) * (2.0 - q);
        return (scale_ * df / (h_ * r)) * displacement;
    }

  private:
    double radius_, h_, scale_;
};
} // namespace apple
