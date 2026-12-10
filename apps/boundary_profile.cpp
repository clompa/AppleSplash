#include "boundary_volume.h"
#include "simulation.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace apple;
namespace {
/** Density support at one probe. This is measurement only: no velocity correction. */
double contribution(const Positions2 &points, const std::vector<double> &weights,
                    const Vec2 &probe, const CubicSpline2D &kernel) {
    double sum = 0.0;
    for (std::size_t k = 0; k < points.size(); ++k)
        sum += weights[k] * kernel.value((probe - points[k]).norm());
    return sum;
}

/** Long straight wall and translating half-space; finite ends are far from probes.
 * The first fluid row is at gap d from the physical wall y=0. All fluid rows
 * translate together when d changes. Therefore fluid support is independent of d;
 * boundary support depends on the separation d+offset. A continuous profile is
 * NOT an interpolation through a fixed lattice with its first row left in place.
 */
class StraightWall {
  public:
    explicit StraightWall(const Config<2> &c) : kernel(c.support_radius) {
        // Three supports of padding isolate the probe from artificial end effects,
        // including the normalization neighborhoods of contributing wall samples.
        const int columns = static_cast<int>(std::ceil(3 * c.support_radius / c.spacing));
        for (int x = -columns; x <= columns; ++x)
            for (int y = 0; y <= columns; ++y)
                fluid.emplace_back(x * c.spacing, y * c.spacing);
        area.assign(fluid.size(), c.particle_volume());
        const int wall_columns =
            static_cast<int>(std::ceil(3 * c.support_radius / c.boundary_spacing));
        for (int x = -wall_columns; x <= wall_columns; ++x)
            wall.emplace_back(x * c.boundary_spacing, 0.0);
        volume = compute_boundary_volumes(wall, kernel);
    }

    double fluid_support(double row_height) const {
        return contribution(fluid, area, {0, row_height}, kernel);
    }
    double boundary_support(double separation, double phase = 0.0) const {
        return contribution(wall, volume, {phase, separation}, kernel);
    }
    double total(double gap, double offset) const {
        return fluid_support(0) + boundary_support(gap + offset);
    }

    // Solve the monotone first-row condition s_fluid + s_boundary(z) = 1.
    // Return a center-to-sample separation, NOT an automatically applied offset.
    double rest_separation() const {
        double lo = 0.0, hi = kernel.radius();
        if (total(lo, 0) <= 1 || total(hi, 0) >= 1)
            throw std::runtime_error("No unique rest-density crossing for this lattice/kernel");
        for (int k = 0; k < 70; ++k) {
            const double mid = 0.5 * (lo + hi);
            if (total(mid, 0) > 1)
                lo = mid;
            else
                hi = mid;
        }
        return 0.5 * (lo + hi);
    }

  private:
    CubicSpline2D kernel;
    Positions2 fluid, wall;
    std::vector<double> area, volume;
};

Json measure_layout(Config<2> c, const StraightWall &flat, const std::string &name) {
    Simulation<2> sim(c);
    const auto &s = sim.particles().density_ratio;
    const auto &x = sim.particles().position;
    const auto &boundary = sim.boundaries();
    const CubicSpline2D kernel(c.support_radius);

    // The actual tank's first particle measures the bottom corner. Split the
    // production density sum independently and verify that the diagnostic agrees.
    const double corner_fluid = contribution(x, std::vector<double>(x.size(), c.particle_volume()),
                                             x.front(), kernel);
    const double corner_boundary = contribution(boundary.position, boundary.volume,
                                                x.front(), kernel);
    if (std::abs(corner_fluid + corner_boundary - s.front()) > 1e-11)
        throw std::runtime_error("Diagnostic density disagrees with production operator");

    const double offset = c.boundary_offset();
    return {{"name", name}, {"offset", offset}, {"offset_ratio", c.boundary_offset_ratio},
            {"straight_first_row", flat.total(0.5*c.spacing, offset)},
            {"straight_second_row", flat.fluid_support(c.spacing) +
                flat.boundary_support(1.5*c.spacing + offset)},
            {"straight_at_physical_wall", flat.total(0, offset)},
            // A positive crossing is necessary evidence of pressure support before
            // point contact, but it is NOT a nonpenetration or stability proof.
            {"straight_rest_gap", flat.rest_separation() - offset},
            {"corner_fluid", corner_fluid}, {"corner_boundary", corner_boundary},
            {"corner_total", s.front()},
            {"tank_max_compression", std::max(*std::max_element(s.begin(), s.end()) - 1, 0.0)}};
}

double corner_matching_offset(Config<2> c) {
    // The first corner particle stays at half a fluid spacing from each physical
    // wall. Only the shared offset changes; recompute volumes for each new geometry.
    // This is a diagnostic fit, not a new boundary formula or production setting.
    Simulation<2> initial(c);
    const auto &fluid = initial.particles().position;
    const CubicSpline2D kernel(c.support_radius);
    const double fluid_part = contribution(fluid, std::vector<double>(fluid.size(), c.particle_volume()),
                                            fluid.front(), kernel);
    auto density = [&](double offset) {
        c.boundary_offset_ratio = offset / c.spacing;
        const SceneBoundaries<2> walls(c);
        return fluid_part + contribution(walls.samples().position, walls.samples().volume,
                                          fluid.front(), kernel);
    };
    double lo = 0.01*c.spacing, hi = 0.99*c.support_radius;
    if (density(lo) <= 1 || density(hi) >= 1)
        throw std::runtime_error("Corner offset scan does not bracket rest density");
    // Segment subdivision counts can change with offset. Retain the noncompressing
    // side of the bracket and verify the final actual tank rather than assuming an
    // exact analytic root or smoothness at every subdivision-count change.
    for (int k = 0; k < 50; ++k) {
        const double mid = 0.5*(lo + hi);
        if (density(mid) > 1)
            lo = mid;
        else
            hi = mid;
    }
    return hi;
}
} // namespace

int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "Usage: boundary_profile CONFIG.json NEW_OUTPUT_DIRECTORY\n";
        return 2;
    }
    try {
        Config<2> c = Config<2>::load(argv[1]);
        // This measurement assumes the initial fluid touches both lower walls and
        // extends beyond the kernel, so free surfaces cannot contaminate the corner.
        if ((c.block.min - c.tank.min).norm() > 1e-12 ||
            (c.block.max - c.block.min).minCoeff() < 2*c.support_radius)
            throw std::runtime_error("Profile requires a wall-aligned block at least two supports wide/high");
        const std::filesystem::path out(argv[2]);
        if (!std::filesystem::create_directory(out))
            throw std::runtime_error("Refusing to overwrite existing profile directory");
        const StraightWall flat(c);
        const double separation = flat.rest_separation();
        const double matching_offset = separation - 0.5*c.spacing;
        const double corner_offset = corner_matching_offset(c);

        std::ofstream profile(out / "profiles.csv");
        profile.exceptions(std::ios::failbit | std::ios::badbit);
        profile.precision(17);
        profile << "layout,offset,gap,row,fluid,boundary,total,half_phase_total\n";
        Json layouts = Json::array();
        for (const auto &entry : std::vector<std::pair<std::string, double>>{
                 {"current", c.boundary_offset_ratio}, {"offset_1dx", 1.0},
                 {"offset_1.5dx", 1.5}, {"flat_matched", matching_offset/c.spacing},
                 {"corner_matched", corner_offset/c.spacing}}) {
            Config<2> trial = c;
            trial.boundary_offset_ratio = entry.second;
            trial.validate();
            layouts.push_back(measure_layout(trial, flat, entry.first));

            // Evaluate the first three fluid layers as the entire fluid half-space
            // approaches the wall. Half-sample tangential phase tests alignment bias.
            for (int k = 0; k <= 80; ++k) {
                const double gap = 2*c.spacing*k/80;
                for (int row = 0; row < 3; ++row) {
                    const double fluid = flat.fluid_support(row*c.spacing);
                    const double distance = gap + row*c.spacing + trial.boundary_offset();
                    const double boundary = flat.boundary_support(distance);
                    profile << entry.first << ',' << trial.boundary_offset() << ',' << gap << ','
                            << row << ',' << fluid << ',' << boundary << ',' << fluid + boundary
                            << ',' << fluid + flat.boundary_support(distance, 0.5*c.boundary_spacing)
                            << '\n';
                }
            }
        }
        // Save enough context to rerun this geometry diagnostic. No production
        // defaults, state, solver settings, or configuration files are modified.
        std::ofstream(out / "config.json") << c.json().dump(2) << '\n';
        const Json result = {{"kind", "static_geometry_diagnostic_no_timestepping"},
                             {"straight_rest_separation", separation},
                             {"flat_matching_offset", matching_offset},
                             {"corner_matching_offset", corner_offset}, {"layouts", layouts}};
        std::ofstream(out / "summary.json") << result.dump(2) << '\n';
        std::cout << result.dump(2) << '\n';
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
