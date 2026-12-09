#pragma once
#include "types.h"
#include <array>
#include <map>
#include <vector>

namespace apple {

/**
 * @brief Deterministic D-dimensional uniform-grid neighbor search (D = 2 or 3).
 * Cell width is also the query radius, so a query visits the 3^D surrounding cells
 * (9 in 2D, 27 in 3D). Ordered cells and stable insertion preserve traversal order.
 */
template <int D> class NeighborGrid {
  public:
    /**
     * @brief Set a positive cell width, normally the kernel support radius.
     */
    explicit NeighborGrid(double cell_width) : width_(cell_width) {}

    /**
     * @brief Replace the grid with indices into the supplied positions array.
     */
    void build(const Positions<D> &positions);

    /**
     * @brief Find indices strictly inside one cell width of the query position.
     * Use the same, unchanged positions array passed to build(); self is included if present.
     */
    std::vector<std::size_t> query(const Vec<D> &p, const Positions<D> &positions) const;

  private:
    /** Integer cell coordinates, one per axis. std::array compares lexicographically,
     * exactly like the std::pair<int, int> used before, so 2D cell order is unchanged.
     */
    using Cell = std::array<int, D>;

    /**
     * @brief Map a finite position to integer cell coordinates, supporting negative positions.
     */
    Cell cell(const Vec<D> &p) const;
    double width_;
    std::map<Cell, std::vector<std::size_t>> cells_;
};
} // namespace apple
