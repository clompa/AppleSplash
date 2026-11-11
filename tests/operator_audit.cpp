#include "simulation.h"
#include <Eigen/Dense>
#include <iostream>
#include <stdexcept>
using namespace apple;
int main() {
    try {
        Config c;
        c.spacing = 0.025;
        c.support_radius = 0.1;
        c.gravity.setZero();
        c.tank = {{0, 0}, {1, 1}};
        c.block = {{0, 0}, {0.15, 0.15}};
        c.max_iterations = 1;
        c.min_density_iterations = 1;
        c.min_divergence_iterations = 1;
        c.min_divergence_neighbors = 0;
        c.divergence_tolerance = 1e-12;
        Simulation sim(c);
        const auto x = sim.particles().position;
        const auto &boundary = sim.boundaries();
        const Eigen::Index n = x.size();
        CubicSpline2D kernel(c.support_radius);
        auto density = [&](const Positions &points) {
            Eigen::VectorXd s = Eigen::VectorXd::Zero(n);
            for (Eigen::Index i = 0; i < n; ++i) {
                for (Eigen::Index j = 0; j < n; ++j)
                    s[i] += c.area() * kernel.value((points[i] - points[j]).norm());
                for (std::size_t b = 0; b < boundary.position.size(); ++b)
                    s[i] +=
                        boundary.area[b] * kernel.value((points[i] - boundary.position[b]).norm());
            }
            return s;
        };
        // Independent centered differences of density, with all boundary samples fixed.
        const double epsilon = 1e-7;
        Eigen::MatrixXd J(n, 2 * n);
        for (Eigen::Index k = 0; k < 2 * n; ++k) {
            auto plus = x, minus = x;
            plus[k / 2][k % 2] += epsilon;
            minus[k / 2][k % 2] -= epsilon;
            J.col(k) = (density(plus) - density(minus)) / (2 * epsilon);
        }
        Eigen::VectorXd velocity(2 * n);
        for (Eigen::Index i = 0; i < n; ++i) {
            velocity[2 * i] = 0.1 * std::sin(i + 1.0);
            velocity[2 * i + 1] = 0.1 * std::cos(2 * i + 0.5);
            sim.particles().velocity[i] = velocity.segment<2>(2 * i);
        }
        sim.update_rates();
        Eigen::VectorXd rate(n);
        for (Eigen::Index i = 0; i < n; ++i)
            rate[i] = sim.particles().density_rate[i];
        const double rate_error = (rate - J * velocity).lpNorm<Eigen::Infinity>();
        const Eigen::VectorXd diagonal = J.rowwise().squaredNorm();
        const Eigen::VectorXd coefficients =
            (c.relaxation * (J * velocity).cwiseMax(0.0).array() / diagonal.array()).matrix();
        const Eigen::VectorXd expected = velocity - J.transpose() * coefficients;
        sim.project_divergence(c.initial_dt);
        Eigen::VectorXd actual(2 * n);
        for (Eigen::Index i = 0; i < n; ++i)
            actual.segment<2>(2 * i) = sim.particles().velocity[i];
        const double correction_error = (actual - expected).lpNorm<Eigen::Infinity>();
        std::cout << "density-rate finite-difference error=" << rate_error
                  << " | correction/adjoint error=" << correction_error << '\n';
        if (rate_error > 1e-7 || correction_error > 1e-7)
            throw std::runtime_error("SPH operator inconsistent with numerical density Jacobian");
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
