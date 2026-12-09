#include "neighbors.h"
#include <cmath>
#include <limits>
#include <stdexcept>
namespace apple {

/**
 * @brief Reject coordinates that cannot safely be represented by grid indices.
 */
template <int D>
typename NeighborGrid<D>::Cell NeighborGrid<D>::cell(const Vec<D> &position) const {
    const Vec<D> scaled_position = position / width_;
    if (!scaled_position.allFinite() ||
        scaled_position.cwiseAbs().maxCoeff() > std::numeric_limits<int>::max() - 2.0)
        throw std::runtime_error("Non-finite or unbounded particle position");
    Cell result;
    for (int axis = 0; axis < D; ++axis)
        result[axis] = static_cast<int>(std::floor(scaled_position[axis]));
    return result;
}

/**
 * @brief Populate cells in original particle order for reproducible neighborhood traversal.
 */
template <int D> void NeighborGrid<D>::build(const Positions<D> &positions) {
    cells_.clear();
    for (std::size_t i = 0; i < positions.size(); ++i)
        cells_[cell(positions[i])].push_back(i);
}

/**
 * @brief Search the 3^D nearby cells, then filter candidates by exact radial distance.
 */
template <int D>
std::vector<std::size_t> NeighborGrid<D>::query(const Vec<D> &position,
                                                const Positions<D> &positions) const {
    std::vector<std::size_t> result;
    const Cell center_cell = cell(position);

    // The support radius equals cell width, so only the surrounding 3^D cells are needed.
    // Offsets are visited in lexicographic order (axis 0 slowest, last axis fastest),
    // the same order as the former nested 2D loops "for dx { for dy }". The neighbor
    // order decides the summation order in SPH sums, so it must not change.
    constexpr int stencil_size = D == 2 ? 9 : 27;
    for (int code = 0; code < stencil_size; ++code) {
        Cell neighbor_cell = center_cell;
        int remaining = code;
        // Decode "code" as D base-3 digits; digit 0, 1, 2 means offset -1, 0, +1.
        for (int axis = D - 1; axis >= 0; --axis) {
            neighbor_cell[axis] += remaining % 3 - 1;
            remaining /= 3;
        }
        const auto cell_entry = cells_.find(neighbor_cell);
        if (cell_entry == cells_.end())
            continue;

        // A cell overlap alone is not enough: retain only points inside radial support.
        for (auto j : cell_entry->second)
            if ((position - positions[j]).squaredNorm() < width_ * width_)
                result.push_back(j);
    }
    return result;
}

// Explicit instantiation: the member functions above are defined in this .cpp file,
// so other files can only use the dimensions compiled here.
template class NeighborGrid<2>;
template class NeighborGrid<3>;
} // namespace apple
