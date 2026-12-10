#include "boundary_sampling.h"
#include "simulation.h"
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
    check(std::abs(actual - expected) < 1e-12, message);
}
void rejects(const Json &input, const char *message) {
    bool rejected = false;
    try {
        Config<2>::parse(input);
    } catch (const std::exception &) {
        rejected = true;
    }
    check(rejected, message);
}
void config_test() {
    const auto defaults = Config<2>::parse(Json::object());
    near(defaults.boundary_spacing, 0.01, "default sample spacing");
    near(defaults.boundary_offset(), 1.3 * defaults.spacing, "default inward offset");
    auto j = defaults.json();
    j["boundaries"] = {{"sample_spacing", 0.01875}, {"inward_offset_ratio", 0.3}};
    const auto c = Config<2>::parse(j);
    check(c.json() == j, "boundary settings survive resolved config round trip");
    for (const auto *key : {"sample_spacing", "inward_offset_ratio"}) {
        for (double invalid : {0.0, -1.0, 100.0}) {
            auto bad = j;
            bad["boundaries"][key] = invalid;
            rejects(bad, "invalid boundary scales rejected");
        }
    }
    for (const auto *key : {"method", "sample_spcing", "sample_spacing_ratio"}) {
        auto bad = j;
        bad["boundaries"][key] = "unsupported";
        rejects(bad, "unknown boundary keys rejected (including a model selector)");
    }
    auto bad = j;
    bad["boundaries"]["sample_spacing"] = 1e-12;
    rejects(bad, "unbounded sample allocation rejected");

    Json independent = {{"sampling", {{"particle_spacing", 0.01}}},
                        {"boundaries", {{"sample_spacing", 0.008}}}};
    const auto coarse = Config<2>::parse(independent);
    independent["sampling"]["particle_spacing"] = 0.005;
    const auto fine = Config<2>::parse(independent);
    near(coarse.boundary_spacing, 0.008, "absolute spacing in metres");
    near(fine.boundary_spacing, coarse.boundary_spacing,
         "fluid refinement does not refine boundary spacing");
    near((fine.tank.max - coarse.tank.max).norm(), 0.0, "tank size is resolution-independent");
    near(fine.boundary_offset(), 1.3 * fine.spacing, "offset retains ratio semantics");
    independent.erase("boundaries");
    near(Config<2>::parse(independent).boundary_spacing, 0.01,
         "omitted boundary spacing defaults to a fixed distance");

    independent = coarse.json();
    independent["boundaries"]["sample_spacing"] = 0.012;
    const auto changed_boundary = Config<2>::parse(independent);
    near(changed_boundary.mass(), coarse.mass(), "boundary spacing does not change fluid mass");
    check(changed_boundary.cell_count(0) == coarse.cell_count(0) && changed_boundary.cell_count(1) == coarse.cell_count(1),
          "boundary spacing does not change fluid particle count");
}

void geometry_test(double sample_spacing, double offset_ratio) {
    Config<2> c;
    // Noninteger wall lengths and a translated tank exercise endpoints and frames.
    c.tank = {{1.2, -0.7}, {2.23, 0.07}};
    c.block = {{1.2, -0.7}, {1.4, -0.5}};
    c.spacing = 0.025;
    c.support_radius = 0.1;
    c.boundary_spacing = sample_spacing;
    c.boundary_offset_ratio = offset_ratio;
    Simulation<2> sim(c);
    const auto &p = sim.boundaries().local_position;
    const auto again = sample_tank_surface(Vec2(c.tank.max - c.tank.min),
                                          c.boundary_spacing, c.boundary_offset());
    check(p == again, "sampling order and positions are deterministic");
    const double width = 1.03, height = 0.77, o = c.boundary_offset();
    const double target = c.boundary_spacing;
    int left_corner = 0, right_corner = 0, left_rim = 0, right_rim = 0;
    Positions2 bottom, left, right;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const auto &x = p[i];
        const bool on_bottom = std::abs(x.y() + o) < 1e-12;
        const bool on_left = std::abs(x.x() + o) < 1e-12;
        const bool on_right = std::abs(x.x() - width - o) < 1e-12;
        check(on_bottom || on_left || on_right, "every sample lies on an offset segment");
        check(x.y() <= height + 1e-12 && x.y() >= -o - 1e-12,
              "no sample extends above the rim or below the bottom layer");
        check(x.x() < 0 || x.x() > width || x.y() < 0,
              "samples lie strictly inside solid, with no top closure");
        if (on_bottom) bottom.push_back(x);
        if (on_left) left.push_back(x);
        if (on_right) right.push_back(x);
        left_corner += on_bottom && on_left;
        right_corner += on_bottom && on_right;
        left_rim += on_left && std::abs(x.y() - height) < 1e-12;
        right_rim += on_right && std::abs(x.y() - height) < 1e-12;
        for (std::size_t j = 0; j < i; ++j)
            check((x - p[j]).norm() > 1e-12, "no duplicate corner or interior samples");
        near((sim.boundaries().position[i] - c.tank.min - x).norm(), 0.0,
             "world position uses the owning body origin");
    }
    check(left_corner == 1 && right_corner == 1 && left_rim == 1 && right_rim == 1,
          "each bottom corner and rim endpoint appears once");
    for (const auto &segment : {bottom, left, right}) {
        check(segment.size() >= 2, "each segment has endpoints");
        const double step = (segment[1] - segment[0]).norm();
        check(step > 0 && step <= target + 1e-12, "spacing respects configured upper bound");
        for (std::size_t k = 1; k < segment.size(); ++k)
            near((segment[k] - segment[k-1]).norm(), step, "uniform segment spacing");
    }
}
} // namespace

int main(int argc, char **argv) {
    try {
        config_test();
        geometry_test(0.025, 0.5);
        geometry_test(0.01875, 0.3);
        geometry_test(0.0375, 1.0);
        // Optional inspectable export of actual sampler output, with default tank dimensions.
        if (argc == 2) {
            const Config<2> c;
            SceneBoundaries<2> walls(c);
            std::ofstream out(argv[1]);
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.precision(17);
            out << "x,y\n";
            for (const auto &x : walls.samples().position)
                out << x.x() << ',' << x.y() << '\n';
        }
        std::cout << "Boundary sampling/configuration checks passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
