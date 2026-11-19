#include "boundary_sampling.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace apple {
Positions sample_tank_surface(const Vec2 &size, double max_spacing, double offset) {
    // Geometry only: reject invalid lengths before subdivision or allocation.
    if (!size.allFinite() || (size.array() <= 0.0).any() ||
        !std::isfinite(max_spacing) || max_spacing <= 0.0 ||
        !std::isfinite(offset) || offset <= 0.0)
        throw std::invalid_argument("Tank surface sampling requires positive finite dimensions");

    Positions samples;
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
} // namespace apple
