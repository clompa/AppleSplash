#pragma once
#include "config.h"
#include <cmath>

namespace apple {

/**
 * @brief Radial cubic spline normalized for 2D area integration.
 * W = 10/(7*pi*h^2) f(r/h), with h = full support radius / 2.
 */
class CubicSpline2D {
  public:
    /**
     * @brief Precompute smoothing length and normalization from a positive support radius.
     */
    explicit CubicSpline2D(double radius)
        : support_radius_(radius), smoothing_length_(radius / 2.0),
          normalization_(10.0 / (7.0 * std::acos(-1.0) * smoothing_length_ * smoothing_length_)) {}

    /**
     * @brief Return the full interaction cutoff [m], not the smoothing length.
     */
    double radius() const {
        return support_radius_;
    }

    /**
     * @brief Return W at a radial distance [m]; zero outside support.
     */
    double value(double distance) const {
        const double normalized_distance = std::abs(distance) / smoothing_length_;
        if (normalized_distance >= 2.0)
            return 0.0;
        if (normalized_distance < 1.0)
            return normalization_ *
                   (1.0 - 1.5 * normalized_distance * normalized_distance +
                    0.75 * normalized_distance * normalized_distance * normalized_distance);
        return normalization_ * 0.25 * std::pow(2.0 - normalized_distance, 3);
    }

    /**
     * @brief Return the gradient with respect to the first particle position.
     * The displacement is x_i-x_j. At zero distance the gradient is defined as zero.
     */
    Vec2 gradient(const Vec2 &displacement) const {
        const double distance = displacement.norm(),
                     normalized_distance = distance / smoothing_length_;

        // Avoid the undefined radial direction at the particle itself.
        if (distance == 0.0 || normalized_distance >= 2.0)
            return Vec2::Zero();

        // Differentiate the same spline used for density to keep the operators consistent.
        const double shape_derivative =
            normalized_distance < 1.0
                ? -3.0 * normalized_distance + 2.25 * normalized_distance * normalized_distance
                : -0.75 * (2.0 - normalized_distance) * (2.0 - normalized_distance);
        return (normalization_ * shape_derivative / (smoothing_length_ * distance)) * displacement;
    }

  private:
    double support_radius_, smoothing_length_, normalization_;
};
} // namespace apple
