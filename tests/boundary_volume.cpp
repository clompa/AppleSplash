#include "boundary_volume.h"
#include "simulation.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace apple;
namespace {
void check(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
void near(double actual, double expected, const char *message) {
    check(std::abs(actual - expected) <= 1e-11 * std::max(std::abs(expected), 1e-12), message);
}

void formula_and_scaling_test() {
    const CubicSpline2D kernel(0.04);
    const Positions2 irregular = {{0, 0}, {0.007, 0.001}, {0.019, 0.004}, {0.1, 0.1}};
    const auto volume = compute_boundary_volumes(irregular, kernel);

    // Independent all-pairs reference checks the grid cutoff, irregular sampling,
    // and self inclusion. The last sample has no neighbors other than itself.
    for (std::size_t b = 0; b < irregular.size(); ++b) {
        double sum = 0.0;
        for (const auto &x : irregular)
            sum += kernel.value((irregular[b] - x).norm());
        near(volume[b], 1.0 / sum, "grid normalization matches all-pairs reference");
        check(std::isfinite(volume[b]) && volume[b] > 0.0, "positive finite volume");
    }
    near(volume.back(), 1.0 / kernel.value(0), "isolated sample includes self");
    check(compute_boundary_volumes({}, kernel).empty(), "empty boundary is supported");

    // Rigid translation preserves the weights; a uniform geometric scaling by
    // three multiplies a 2D effective volume by nine, not twenty-seven.
    Positions2 translated, scaled;
    for (const auto &x : irregular) {
        translated.push_back(x + Vec2(0.2, -0.3));
        scaled.push_back(3.0 * x);
    }
    const auto shifted = compute_boundary_volumes(translated, kernel);
    const auto larger = compute_boundary_volumes(scaled, CubicSpline2D(0.12));
    for (std::size_t b = 0; b < irregular.size(); ++b) {
        near(shifted[b], volume[b], "translation preserves normalization");
        near(larger[b], 9.0 * volume[b], "2D volume has area units");
    }
}

Positions2 line(double spacing) {
    Positions2 points;
    for (int k = -static_cast<int>(0.3 / spacing); k <= static_cast<int>(0.3 / spacing); ++k)
        points.emplace_back(k * spacing, -0.005);
    return points;
}
double support(const Positions2 &points, const std::vector<double> &volume,
               const Vec2 &probe, const CubicSpline2D &kernel) {
    double sum = 0.0;
    for (std::size_t k = 0; k < points.size(); ++k)
        sum += volume[k] * kernel.value((probe - points[k]).norm());
    return sum;
}
void sampling_density_test() {
    const CubicSpline2D kernel(0.04);
    const auto coarse = line(0.01), fine = line(0.005);
    const auto vc = compute_boundary_volumes(coarse, kernel);
    const auto vf = compute_boundary_volumes(fine, kernel);

    // Twice as many line samples should halve their individual shares, while
    // preserving the field seen by a fluid probe (up to quadrature error).
    near(vf[fine.size()/2], 0.5 * vc[coarse.size()/2], "line refinement halves volume");
    const Vec2 probe(0, 0.005);
    const double coarse_support = support(coarse, vc, probe, kernel);
    const double fine_support = support(fine, vf, probe, kernel);
    check(std::abs(fine_support - coarse_support) < 0.002,
          "refining a straight wall preserves its support approximately");

    // Exact duplicate samples are not produced by the tank sampler. Nevertheless,
    // normalization must divide their shares rather than double the support.
    auto doubled = coarse;
    doubled.insert(doubled.end(), coarse.begin(), coarse.end());
    const auto vd = compute_boundary_volumes(doubled, kernel);
    near(support(doubled, vd, probe, kernel), coarse_support,
         "duplicated sampling leaves total support unchanged");
}

void material_independence_test() {
    Config<2> c;
    const SceneBoundaries<2> original(c);
    c.rest_density *= 2.0;
    c.slice_depth *= 3.0;
    const SceneBoundaries<2> changed(c);
    // V_b depends only on geometry and kernel, not on density or slice depth.
    // Those material factors belong in physical mass / Psi, not normalization.
    check(original.samples().volume == changed.samples().volume,
          "material and depth do not change 2D boundary volumes");
}

void initial_density_report(const char *path) {
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.precision(17);
    out << "boundary_spacing,samples,volume_min,volume_max,corner_density_ratio,"
           "bottom_density_ratio,interior_density_ratio,density_ratio_max\n";
    // Keep the fluid lattice, kernel and wall offset fixed; vary only boundary
    // resolution. Measure startup support rather than asserting s=1 at a wall.
    for (double spacing : {0.01, 0.008, 0.005, 0.0025}) {
        Config<2> c;
        c.boundary_spacing = spacing;
        Simulation<2> sim(c);
        const auto &v = sim.boundaries().volume;
        const auto &s = sim.particles().density_ratio;
        const auto bounds = std::minmax_element(v.begin(), v.end());
        out << spacing << ',' << v.size() << ',' << *bounds.first << ',' << *bounds.second
            << ',' << s[0] << ',' << s[25] << ',' << s[25 + c.cell_count(0)*25]
            << ',' << *std::max_element(s.begin(), s.end()) << '\n';
    }
}
} // namespace

int main(int argc, char **argv) {
    try {
        formula_and_scaling_test();
        sampling_density_test();
        material_independence_test();
        if (argc == 2)
            initial_density_report(argv[1]);
        std::cout << "Akinci volume, self, scaling and refinement checks passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
