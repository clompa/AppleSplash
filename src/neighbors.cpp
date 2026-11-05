#include "neighbors.h"
#include <cmath>
#include <limits>
#include <stdexcept>
namespace apple {
NeighborGrid::Cell NeighborGrid::cell(const Vec2 &p) const {
    const Vec2 q = p / width_;
    if (!q.allFinite() || q.cwiseAbs().maxCoeff() > std::numeric_limits<int>::max() - 2.0)
        throw std::runtime_error("Non-finite or unbounded particle position");
    return {static_cast<int>(std::floor(q.x())), static_cast<int>(std::floor(q.y()))};
}
void NeighborGrid::build(const Positions &positions) {
    cells_.clear();
    for (std::size_t i = 0; i < positions.size(); ++i)
        cells_[cell(positions[i])].push_back(i);
}
std::vector<std::size_t> NeighborGrid::query(const Vec2 &p, const Positions &positions) const {
    std::vector<std::size_t> result;
    const auto c = cell(p);
    for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy) {
            const auto it = cells_.find({c.first + dx, c.second + dy});
            if (it == cells_.end())
                continue;
            for (auto j : it->second)
                if ((p - positions[j]).squaredNorm() < width_ * width_)
                    result.push_back(j);
        }
    return result;
}
} // namespace apple
