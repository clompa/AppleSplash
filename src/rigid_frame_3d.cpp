#include "rigid_frame_3d.h"
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <stdexcept>

namespace apple {
PrincipalFrame3D principal_frame(const Eigen::Matrix3d &body_inertia) {
    // Symmetrize only after checking numerical symmetry. This removes roundoff,
    // rather than silently replacing an invalid tensor with different mechanics.
    const double scale = body_inertia.cwiseAbs().maxCoeff();
    if (!body_inertia.allFinite() || !(scale > 0) ||
        (body_inertia - body_inertia.transpose()).cwiseAbs().maxCoeff() > 1e-10 * scale)
        throw std::invalid_argument("Rigid inertia must be finite and symmetric");
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(
        0.5 * (body_inertia + body_inertia.transpose()));
    if (solver.info() != Eigen::Success || solver.eigenvalues().minCoeff() <= 0)
        throw std::invalid_argument("Rigid inertia must be positive definite");

    // Eigenvectors are principal directions. Eigenvector signs are arbitrary;
    // a reflection represents the same tensor but cannot become a quaternion.
    PrincipalFrame3D frame;
    frame.body_from_principal = solver.eigenvectors();
    if (frame.body_from_principal.determinant() < 0)
        frame.body_from_principal.col(2) *= -1;
    frame.inertia = solver.eigenvalues();
    return frame;
}
} // namespace apple
