#include "boundary_volume.h"
#include "neighbors.h"
#include <cmath>
#include <stdexcept>

namespace apple {
std::vector<double> compute_boundary_volumes(const Positions2 &positions,
                                            const CubicSpline2D &kernel) {
    if (!std::isfinite(kernel.radius()) || kernel.radius() <= 0.0)
        throw std::invalid_argument("Boundary normalization requires positive kernel support");

    // Build a boundary-only search. Its cutoff matches the density kernel exactly;
    // a uniform grid avoids checking every pair on a densely sampled wall.
    NeighborGrid<2> grid(kernel.radius());
    grid.build(positions);
    std::vector<double> volume(positions.size());

    for (std::size_t b = 0; b < positions.size(); ++b) {
        // Akinci's sampling density delta_b includes W(0). Do not exclude self:
        // even an isolated sample needs a finite, well-defined effective volume.
        double kernel_sum = 0.0;
        for (auto k : grid.query(positions[b], positions))
            kernel_sum += kernel.value((positions[b] - positions[k]).norm());

        // Dense sampling increases the denominator, reducing each sample's share.
        // Reject invalid values rather than silently clipping the paper's formula.
        if (!std::isfinite(kernel_sum) || kernel_sum <= 0.0)
            throw std::runtime_error("Invalid boundary kernel sum in Akinci normalization");
        volume[b] = 1.0 / kernel_sum;
        if (!std::isfinite(volume[b]) || volume[b] <= 0.0)
            throw std::runtime_error("Invalid effective boundary volume");
    }
    return volume;
}
} // namespace apple
