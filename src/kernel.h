#pragma once
#include "types.h"
#include <cmath>

namespace apple {

/**
 * @brief Radial cubic spline (Monaghan B-spline) normalized for D-dimensional integration.
 * W = sigma_D f(r/h), with h = full support radius / 2 and
 *   sigma_2 = 10/(7*pi*h^2)  (integrates to one over an area),
 *   sigma_3 = 1/(pi*h^3)     (integrates to one over a volume).
 * Only sigma depends on D; f, its derivative and the support are identical.
 */
template <int D> class CubicSpline {
    static_assert(D == 2 || D == 3, "CubicSpline is defined for D = 2 or D = 3");

  public:
    /**
     * @brief Precompute smoothing length and normalization from a positive support radius.
     */
    explicit CubicSpline(double radius)
        : support_radius_(radius), smoothing_length_(radius / 2.0),
          normalization_(normalization(smoothing_length_)) {}

    /**
     * @brief Return the full interaction cutoff [m], not the smoothing length.
     */
    double radius() const {
        return support_radius_;
    }

    /**
     * @brief Return W at a radial distance [m]; zero outside support.
     * Units: 1/m^D (1/m² in 2D, 1/m³ in 3D).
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
    Vec<D> gradient(const Vec<D> &displacement) const {
        const double distance = displacement.norm(),
                     normalized_distance = distance / smoothing_length_;

        // Avoid the undefined radial direction at the particle itself.
        if (distance == 0.0 || normalized_distance >= 2.0)
            return Vec<D>::Zero();

        // Differentiate the same spline used for density to keep the operators consistent.
        const double shape_derivative =
            normalized_distance < 1.0
                ? -3.0 * normalized_distance + 2.25 * normalized_distance * normalized_distance
                : -0.75 * (2.0 - normalized_distance) * (2.0 - normalized_distance);
        return (normalization_ * shape_derivative / (smoothing_length_ * distance)) * displacement;
    }

  private:
    /** sigma_D for smoothing length h; the 2D expression is kept exactly as before. */
    static double normalization(double h) {
        if constexpr (D == 2)
            return 10.0 / (7.0 * std::acos(-1.0) * h * h);
        else
            return 1.0 / (std::acos(-1.0) * h * h * h);
    }

    double support_radius_, smoothing_length_, normalization_;
};
using CubicSpline2D = CubicSpline<2>;
using CubicSpline3D = CubicSpline<3>;
} // namespace apple
