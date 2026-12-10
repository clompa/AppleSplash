#include "sph_operators.h"
#include "config.h"
#include "scene_initialization.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace apple;
namespace {
void require(bool condition, const char *message) {
    if (!condition)
        throw std::runtime_error(message);
}
template <int D> Eigen::VectorXd flatten(const Positions<D> &vectors) {
    Eigen::VectorXd result(D * vectors.size());
    for (std::size_t i = 0; i < vectors.size(); ++i)
        result.template segment<D>(D * i) = vectors[i];
    return result;
}

/** 2D scenes: a straight floor patch or a corner patch, optionally around a circle
 * or rectangle; depth only scales mass (the operators use rest-volume fractions). */
Config<2> scene_2d(bool corner, double boundary_spacing, double depth, bool with_circle,
                   BodyShape shape) {
    Config<2> c;
    c.spacing = 0.025;
    c.boundary_spacing = boundary_spacing;
    c.slice_depth = depth;
    c.support_radius = 0.1;
    c.tank = {{0, 0}, {1, 1}};
    c.block = corner ? Box2{{0, 0}, {0.15, 0.15}} : Box2{{0.4, 0}, {0.55, 0.15}};
    // A curved boundary exercises the same operators with different geometry.
    // Keep the patch small enough to form a dense, all-pairs finite-difference J.
    if (with_circle) {
        c.block = {{0.36, 0.3}, {0.64, 0.55}};
        c.objects.push_back({"circle", {0.5, 0.4}, 0.08, 600.0});
        if (shape == BodyShape::Rectangle) {
            c.objects[0].shape = shape;
            c.objects[0].size = {0.16, 0.08};
            c.objects[0].angle = 0.4;
        }
    }
    c.validate();
    return c;
}

/** 3D scenes (3D support 2 spacings): a 4 x 3 x 4 patch on the middle of the floor, or
 * in a corner touching the floor and two walls, in a small tank (the all-pairs density
 * below loops over every boundary sample). */
Config<3> scene_3d(bool corner, double boundary_spacing) {
    Config<3> c;
    c.spacing = 0.025;
    c.boundary_spacing = boundary_spacing;
    c.support_radius = 2.0 * c.spacing;
    c.tank = {{0, 0, 0}, {0.3, 0.3, 0.3}};
    c.block = corner ? Box3{{0, 0, 0}, {0.1, 0.075, 0.1}}
                     : Box3{{0.1, 0, 0.1}, {0.2, 0.075, 0.2}};
    c.validate();
    return c;
}

template <int D> void audit(const Config<D> &c, const std::string &name) {
    const SceneBoundaries<D> walls(c);
    const auto &boundary = walls.samples();
    Particles<D> p;
    p.position = sample_initial_fluid(c);
    p.velocity.assign(p.position.size(), Vec<D>::Zero());
    SphOperators<D> geometry(c, boundary);
    geometry.rebuild(p, boundary);
    const auto positions = p.position;
    const Eigen::Index n = positions.size();
    const CubicSpline<D> kernel(c.support_radius);

    // This all-pairs density calculation does not use the production neighbor
    // lists or gradient cache. Boundary positions AND V_b stay fixed when fluid
    // coordinates are perturbed: they are not independent velocity unknowns.
    auto density = [&](const Positions<D> &points) {
        Eigen::VectorXd s(n);
        for (Eigen::Index i = 0; i < n; ++i) {
            s[i] = 0.0;
            for (Eigen::Index j = 0; j < n; ++j)
                s[i] += c.particle_volume() * kernel.value((points[i]-points[j]).norm());
            for (std::size_t b = 0; b < boundary.position.size(); ++b)
                s[i] += boundary.volume[b] * kernel.value((points[i]-boundary.position[b]).norm());
        }
        return s;
    };
    const auto reference_density = density(positions);
    double density_error = 0.0;
    for (Eigen::Index i = 0; i < n; ++i)
        density_error = std::max(density_error, std::abs(reference_density[i]-p.density_ratio[i]));

    // Centered differences form every column of the fluid density Jacobian J.
    // No solver or geometric contact operation is invoked anywhere in this audit.
    const double epsilon = 1e-7;
    Eigen::MatrixXd J(n, D*n);
    for (Eigen::Index k = 0; k < D*n; ++k) {
        auto plus = positions, minus = positions;
        plus[k/D][k%D] += epsilon;
        minus[k/D][k%D] -= epsilon;
        J.col(k) = (density(plus)-density(minus))/(2*epsilon);
    }
    // Arbitrary smooth test velocities (third component only in 3D).
    for (Eigen::Index i = 0; i < n; ++i) {
        const double components[3] = {0.1*std::sin(i+1.0), 0.1*std::cos(2*i+0.5),
                                      0.1*std::sin(3*i+0.2)};
        for (int a = 0; a < D; ++a)
            p.velocity[i][a] = components[a];
    }
    geometry.update_rates(p);
    const Eigen::VectorXd velocity = flatten<D>(p.velocity);
    const Eigen::VectorXd expected_rate = J*velocity;
    double rate_error = 0.0, divergence_error = 0.0;
    for (Eigen::Index i = 0; i < n; ++i) {
        rate_error = std::max(rate_error, std::abs(p.density_rate[i]-expected_rate[i]));
        // Positive density rate means compression, hence NEGATIVE divergence.
        divergence_error = std::max(divergence_error,
            std::abs(p.divergence[i] + expected_rate[i]/reference_density[i]));
    }

    // The Jacobi diagonal must equal each row's squared norm, with the existing
    // dimensional floor. Adding squared boundary-neighbor gradients would fail.
    const Eigen::VectorXd diagonal = J.rowwise().squaredNorm();
    double diagonal_error = 0.0;
    for (Eigen::Index i = 0; i < n; ++i) {
        const double inverse = 1/std::max(diagonal[i], 1e-6/(c.rest_density*c.rest_density));
        diagonal_error = std::max(diagonal_error,
                                  std::abs(geometry.inverse_diagonal()[i]/inverse-1));
    }

    // Arbitrary SIGNED coefficients exercise both pressure application and release,
    // rather than only the positive coefficients generated by one projection step.
    std::vector<double> coefficients(n);
    Eigen::VectorXd cvec(n);
    for (Eigen::Index i = 0; i < n; ++i)
        cvec[i] = coefficients[i] = 0.001*std::sin(0.7*i+0.3);
    const Eigen::VectorXd expected_velocity = velocity-J.transpose()*cvec;
    geometry.apply_pressure(p, coefficients);
    const double correction_error = (flatten<D>(p.velocity)-expected_velocity).template lpNorm<Eigen::Infinity>();

    // Moving bodies are outside scope, but static weights and geometry must not be
    // mutated by a velocity operation. Rebuilding density must reproduce the state.
    geometry.rebuild(p, boundary);
    for (Eigen::Index i = 0; i < n; ++i)
        require(std::abs(p.density_ratio[i]-reference_density[i]) < 1e-12,
                "pressure correction changed geometry/density");
    std::cout << D << "D " << name << " particles=" << n << " samples=" << boundary.position.size()
              << " density=" << density_error << " rate=" << rate_error
              << " divergence=" << divergence_error << " diagonal(relative)=" << diagonal_error
              << " adjoint=" << correction_error << '\n';
    require(density_error < 1e-12, "density sum mismatch");
    require(rate_error < 1e-7, "density-rate Jacobian mismatch");
    require(divergence_error < 1e-7, "compression/divergence sign or scaling mismatch");
    require(diagonal_error < 1e-7, "static-boundary diagonal mismatch");
    require(correction_error < 1e-7, "pressure/Jacobian-transpose mismatch");
}
} // namespace
int main() {
    try {
        for (bool corner : {false, true})
            for (double spacing : {0.025, 0.0125, 0.02})
                for (double depth : {0.7, 2.3})
                    audit(scene_2d(corner, spacing, depth, false, BodyShape::Circle),
                          std::string(corner ? "corner" : "straight") + " ds=" +
                              std::to_string(spacing) + " depth=" + std::to_string(depth));
        audit(scene_2d(false, 0.02, 0.7, true, BodyShape::Circle), "circle");
        audit(scene_2d(false, 0.02, 0.7, true, BodyShape::Rectangle), "rectangle");
        // 3D: the same operator identities with the 3D kernel, grid and tank samples.
        for (bool corner : {false, true})
            for (double spacing : {0.025, 0.0125, 0.02})
                audit(scene_3d(corner, spacing),
                      std::string(corner ? "corner" : "floor") + " ds=" + std::to_string(spacing));
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
