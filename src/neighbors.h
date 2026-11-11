#pragma once
#include "config.h"
#include <map>
#include <vector>

namespace apple {
using Positions = std::vector<Vec2>;

/**
 * @brief Deterministic 2D uniform-grid neighbor search.
 * Cell width is also the query radius. Ordered cells and stable insertion preserve traversal order.
 */
class NeighborGrid {
  public:
    /**
     * @brief Set a positive cell width, normally the kernel support radius.
     */
    explicit NeighborGrid(double cell_width) : width_(cell_width) {}

    /**
     * @brief Replace the grid with indices into the supplied positions array.
     */
    void build(const Positions &positions);

    /**
     * @brief Find indices strictly inside one cell width of the query position.
     * Use the same, unchanged positions array passed to build(); self is included if present.
     */
    std::vector<std::size_t> query(const Vec2 &p, const Positions &positions) const;

  private:
    using Cell = std::pair<int, int>;

    /**
     * @brief Map a finite position to integer cell coordinates, supporting negative positions.
     */
    Cell cell(const Vec2 &p) const;
    double width_;
    std::map<Cell, std::vector<std::size_t>> cells_;
};
} // namespace apple
