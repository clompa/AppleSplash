#include "boundary_sampling.h"
#include "rigid_geometry.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace apple {
Positions2 sample_tank_surface(const Vec2 &size, double max_spacing, double offset) {
    // Geometry only: reject invalid lengths before subdivision or allocation.
    if (!size.allFinite() || (size.array() <= 0.0).any() ||
        !std::isfinite(max_spacing) || max_spacing <= 0.0 ||
        !std::isfinite(offset) || offset <= 0.0)
        throw std::invalid_argument("Tank surface sampling requires positive finite dimensions");

    Positions2 samples;
    // Use ceil so the actual segment spacing never exceeds the requested target.
    // Including a start is optional because adjoining segments share a corner.
    auto segment = [&](const Vec2 &start, const Vec2 &end, bool include_start) {
        const double divisions = std::max(1.0, std::ceil((end - start).norm() / max_spacing));
        if (!std::isfinite(divisions) || divisions > 1000000)
            throw std::invalid_argument("Tank surface sampling exceeds one million intervals");
        const auto count = static_cast<std::size_t>(divisions);
        if (samples.size() + count + (include_start ? 1 : 0) > 1000000)
            throw std::invalid_argument("Tank surface sampling exceeds one million samples");
        // Interpolate internal samples, but use the exact endpoint at the rim/corner.
        for (std::size_t k = include_start ? 0 : 1; k <= count; ++k)
            samples.push_back(k == count ? end :
                              start + (static_cast<double>(k) / count) * (end - start));
    };

    const Vec2 bottom_left(-offset, -offset);
    const Vec2 bottom_right(size.x() + offset, -offset);
    // Stable order: bottom left-to-right, left bottom-to-top, right bottom-to-top.
    // Both bottom corners belong to the bottom segment; side starts are omitted.
    segment(bottom_left, bottom_right, true);
    segment(bottom_left, Vec2(-offset, size.y()), false);
    segment(bottom_right, Vec2(size.x() + offset, size.y()), false);
    return samples;
}

Positions2 sample_circle_surface(double physical_radius, double max_spacing, double offset) {
    // Keep physical geometry distinct from the inward ring used by SPH support.
    if (!std::isfinite(physical_radius) || !std::isfinite(max_spacing) ||
        !std::isfinite(offset) || max_spacing <= 0 || offset <= 0 || physical_radius <= offset)
        throw std::invalid_argument("Circle sampling requires radius > offset > 0 and positive spacing");
    const double ring_radius = physical_radius - offset;
    const double pi = std::acos(-1.0);
    const double count = std::max(3.0, std::ceil(2 * pi * ring_radius / max_spacing));
    if (!std::isfinite(count) || count > 1000000)
        throw std::invalid_argument("Circle sampling exceeds one million samples");

    // Equal angular increments give uniform arc-length spacing. Rotation into the
    // world frame belongs to scene synchronization, not this geometry-only helper.
    Positions2 samples;
    samples.reserve(static_cast<std::size_t>(count));
    for (std::size_t k = 0; k < static_cast<std::size_t>(count); ++k) {
        const double angle = 2 * pi * k / count;
        samples.emplace_back(ring_radius * std::cos(angle), ring_radius * std::sin(angle));
    }
    return samples;
}
Positions2 sample_rectangle_surface(const Vec2 &size, double max_spacing, double offset) {
    // Insetting BOTH faces moves a shared corner diagonally by sqrt(2)*offset.
    // Akinci normalization handles this arrangement; no corner normal is needed.
    if (!size.allFinite() || !std::isfinite(max_spacing) || max_spacing <= 0.0 ||
        !std::isfinite(offset) || offset <= 0.0 || (size.array() <= 2.0 * offset).any())
        throw std::invalid_argument("Rectangle sampling requires both dimensions > 2*offset");
    const auto corners = rectangle_corners(size - Vec2::Constant(2.0 * offset));
    Positions2 samples;

    // Include each edge's start and omit its end: adjoining edges share one corner.
    // Ceil keeps edge spacing at or below the requested target, deterministically.
    for (std::size_t edge = 0; edge < 4; ++edge) {
        const Vec2 delta = corners[(edge + 1) % 4] - corners[edge];
        const double count = std::ceil(delta.norm() / max_spacing);
        if (!std::isfinite(count) || samples.size() + count > 1000000)
            throw std::invalid_argument("Rectangle sampling exceeds one million samples");
        for (std::size_t k = 0; k < static_cast<std::size_t>(count); ++k)
            samples.push_back(corners[edge] + (k / count) * delta);
    }
    return samples;
}

Positions2 sample_object_surface(const ObjectConfig<2> &object, double max_spacing, double offset) {
    return object.shape == BodyShape::Circle ?
        sample_circle_surface(object.radius, max_spacing, offset) :
        sample_rectangle_surface(object.size, max_spacing, offset);
}

Positions3 sample_tank_surface(const Vec3 &size, double max_spacing, double offset) {
    if (!size.allFinite() || (size.array() <= 0.0).any() ||
        !std::isfinite(max_spacing) || max_spacing <= 0.0 ||
        !std::isfinite(offset) || offset <= 0.0)
        throw std::invalid_argument("Tank surface sampling requires positive finite dimensions");

    // Grid coordinates per axis, from start to end in equal steps no longer than
    // max_spacing; the last coordinate is the exact end (rim / outer face).
    auto coordinates = [&](double start, double end) {
        const double divisions = std::max(1.0, std::ceil((end - start) / max_spacing));
        if (!std::isfinite(divisions) || divisions > 1000000)
            throw std::invalid_argument("Tank surface sampling exceeds one million intervals");
        const auto count = static_cast<std::size_t>(divisions);
        std::vector<double> values(count + 1);
        for (std::size_t k = 0; k <= count; ++k)
            values[k] = k == count ? end : start + (static_cast<double>(k) / count) * (end - start);
        return values;
    };
    const auto x = coordinates(-offset, size.x() + offset);
    const auto y = coordinates(-offset, size.y());
    const auto z = coordinates(-offset, size.z() + offset);
    const std::size_t nx = x.size(), ny = y.size(), nz = z.size();
    const double total = static_cast<double>(nx) * nz +
                         2.0 * (ny - 1) * nz + 2.0 * (ny - 1) * (nx - 2);
    if (total > 1000000)
        throw std::invalid_argument("Tank surface sampling exceeds one million samples");

    Positions3 samples;
    samples.reserve(static_cast<std::size_t>(total));
    // Floor, including all of its edges and corners.
    for (std::size_t k = 0; k < nz; ++k)
        for (std::size_t i = 0; i < nx; ++i)
            samples.emplace_back(x[i], y[0], z[k]);
    // x walls: every z, from the second y level up to the rim.
    for (std::size_t i : {std::size_t{0}, nx - 1})
        for (std::size_t j = 1; j < ny; ++j)
            for (std::size_t k = 0; k < nz; ++k)
                samples.emplace_back(x[i], y[j], z[k]);
    // z walls: only interior x, since the vertical edges belong to the x walls.
    for (std::size_t k : {std::size_t{0}, nz - 1})
        for (std::size_t j = 1; j < ny; ++j)
            for (std::size_t i = 1; i + 1 < nx; ++i)
                samples.emplace_back(x[i], y[j], z[k]);
    return samples;
}

Positions3 sample_object_surface(const ObjectConfig<3> &object, double, double) {
    // Prepared coordinates already contain the object's own inset and spacing.
    // The tank's sampling parameters must not offset or resample them again.
    return object.asset->samples;
}
} // namespace apple
