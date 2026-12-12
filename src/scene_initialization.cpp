#include "scene_initialization.h"
#include "config.h"
#include "rigid_geometry.h"
#include <array>

namespace apple {
template <int D>
bool initial_fluid_position_allowed(const Vec<D> &position, const Config<D> &config) {
    // Fluid centers start outside the solid plus a half-cell clearance. This is
    // an initialization convention, not a pressure law or a runtime collision fix.
    for (const auto &object : config.objects) {
        // Keep the original circle comparison exactly; rectangles use distance to
        // the rotated physical faces/corners, with the same half-cell clearance.
        bool excluded;
        if constexpr (D == 2)
            excluded = object.shape == BodyShape::Circle ?
                (position - object.position).norm() < object.radius + 0.5 * config.spacing :
                object_distance(position, object) < 0.5 * config.spacing;
        else
            excluded = object_distance_below(position, object, 0.5 * config.spacing);
        if (excluded)
            return false;
    }
    return true;
}

namespace {
template <int D, typename Visitor>
void visit_initial_fluid(const Config<D> &config, Visitor visitor) {
    // One traversal keeps counting, generation and stable particle ordering aligned.
    // IDs are assigned after filtering; skipped candidates never become particles.
    // The cell index counts like an odometer: axis 0 (x) fastest, then y, then z.
    // In 2D this is exactly the former "for y { for x { ... } }" order.
    std::array<std::size_t, D> count, index{};
    for (int axis = 0; axis < D; ++axis) {
        count[axis] = config.cell_count(axis);
        if (count[axis] == 0)
            return;
    }
    while (true) {
        Vec<D> cell;
        for (int axis = 0; axis < D; ++axis)
            cell[axis] = index[axis] + 0.5;
        const Vec<D> position = config.block.min + config.spacing * cell;
        if (initial_fluid_position_allowed(position, config))
            visitor(position);
        int axis = 0;
        while (axis < D && ++index[axis] == count[axis])
            index[axis++] = 0;
        if (axis == D)
            return;
    }
}
} // namespace

template <int D> Positions<D> sample_initial_fluid(const Config<D> &config) {
    Positions<D> positions;
    visit_initial_fluid(config, [&](const Vec<D> &position) { positions.push_back(position); });
    return positions;
}

template <int D> std::size_t initial_fluid_count(const Config<D> &config) {
    // Preserve the cheap original count for scenes without exclusion geometry.
    if (config.objects.empty())
        return config.lattice_size();
    std::size_t count = 0;
    visit_initial_fluid(config, [&](const Vec<D> &) { ++count; });
    return count;
}

// Both dimensions share lattice traversal and physical-surface clearance.
template bool initial_fluid_position_allowed<2>(const Vec<2> &, const Config<2> &);
template Positions<2> sample_initial_fluid<2>(const Config<2> &);
template std::size_t initial_fluid_count<2>(const Config<2> &);
template bool initial_fluid_position_allowed<3>(const Vec<3> &, const Config<3> &);
template Positions<3> sample_initial_fluid<3>(const Config<3> &);
template std::size_t initial_fluid_count<3>(const Config<3> &);
} // namespace apple
