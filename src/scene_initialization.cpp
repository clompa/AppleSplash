#include "scene_initialization.h"
#include "config.h"
#include "rigid_geometry.h"

namespace apple {
bool initial_fluid_position_allowed(const Vec2 &position, const Config<2> &config) {
    // Fluid centers start outside the solid plus a half-cell clearance. This is
    // an initialization convention, not a pressure law or a runtime collision fix.
    for (const auto &object : config.objects) {
        // Keep the original circle comparison exactly; rectangles use distance to
        // the rotated physical faces/corners, with the same half-cell clearance.
        const bool excluded = object.shape == BodyShape::Circle ?
            (position - object.position).norm() < object.radius + 0.5 * config.spacing :
            object_distance(position, object) < 0.5 * config.spacing;
        if (excluded)
            return false;
    }
    return true;
}

namespace {
template <typename Visitor>
void visit_initial_fluid(const Config<2> &config, Visitor visitor) {
    // One traversal keeps counting, generation and stable particle ordering aligned.
    // IDs are assigned after filtering; skipped candidates never become particles.
    for (std::size_t y = 0; y < config.cell_count(1); ++y)
        for (std::size_t x = 0; x < config.cell_count(0); ++x) {
            const Vec2 position = config.block.min + config.spacing * Vec2(x + 0.5, y + 0.5);
            if (initial_fluid_position_allowed(position, config))
                visitor(position);
        }
}
} // namespace

Positions2 sample_initial_fluid(const Config<2> &config) {
    Positions2 positions;
    visit_initial_fluid(config, [&](const Vec2 &position) { positions.push_back(position); });
    return positions;
}

std::size_t initial_fluid_count(const Config<2> &config) {
    // Preserve the cheap original count for scenes without exclusion geometry.
    if (config.objects.empty())
        return config.lattice_size();
    std::size_t count = 0;
    visit_initial_fluid(config, [&](const Vec2 &) { ++count; });
    return count;
}
} // namespace apple
