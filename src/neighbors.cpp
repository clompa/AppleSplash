#include "neighbors.h"
#include <cmath>
#include <limits>
#include <stdexcept>
namespace apple {

/**
 * @brief Reject coordinates that cannot safely be represented by grid indices.
 */
NeighborGrid::Cell NeighborGrid::cell(const Vec2 &position) const {
    const Vec2 scaled_position = position / width_;
    if (!scaled_position.allFinite() ||
        scaled_position.cwiseAbs().maxCoeff() > std::numeric_limits<int>::max() - 2.0)
        throw std::runtime_error("Non-finite or unbounded particle position");
    return {static_cast<int>(std::floor(scaled_position.x())),
            static_cast<int>(std::floor(scaled_position.y()))};
}

/**
 * @brief Populate cells in original particle order for reproducible neighborhood traversal.
 */
void NeighborGrid::build(const Positions &positions) {
    cells_.clear();
    for (std::size_t i = 0; i < positions.size(); ++i)
        cells_[cell(positions[i])].push_back(i);
}

/**
 * @brief Search nine nearby cells, then filter candidates by exact radial distance.
 */
std::vector<std::size_t> NeighborGrid::query(const Vec2 &position,
                                             const Positions &positions) const {
    std::vector<std::size_t> result;
    const auto center_cell = cell(position);

    // The support radius equals cell width, so only the surrounding 3x3 cells are needed.
    for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy) {
            const auto cell_entry = cells_.find({center_cell.first + dx, center_cell.second + dy});
            if (cell_entry == cells_.end())
                continue;

            // A cell overlap alone is not enough: retain only points inside radial support.
            for (auto j : cell_entry->second)
                if ((position - positions[j]).squaredNorm() < width_ * width_)
                    result.push_back(j);
        }
    return result;
}
} // namespace apple
