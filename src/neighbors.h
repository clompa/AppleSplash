#pragma once
#include "config.h"
#include <map>
#include <vector>

namespace apple {
using Positions = std::vector<Vec2>;
// Ordered cells and stable particle insertion make traversal deterministic.
class NeighborGrid {
  public:
    explicit NeighborGrid(double cell_width) : width_(cell_width) {}
    void build(const Positions &positions);
    std::vector<std::size_t> query(const Vec2 &p, const Positions &positions) const;

  private:
    using Cell = std::pair<int, int>;
    Cell cell(const Vec2 &p) const;
    double width_;
    std::map<Cell, std::vector<std::size_t>> cells_;
};
} // namespace apple
