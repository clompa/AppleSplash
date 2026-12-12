#pragma once
#include "types.h"

namespace apple {
/** An internal rigid basis for engines that require diagonal local inertia.
 * Q maps principal coordinates to the asset's existing body coordinates:
 * I_body = Q * diag(inertia) * Q^T. Both origins are the physical COM.
 * Exported geometry and user-facing body poses stay in their original frame.
 */
struct PrincipalFrame3D {
    Eigen::Matrix3d body_from_principal = Eigen::Matrix3d::Identity();
    Vec3 inertia = Vec3::Zero(); // Principal moments [kg m²].
};

/** Diagonalize a finite, symmetric, positive-definite physical COM tensor.
 * Returns a right-handed orthonormal basis, retaining off-diagonal information.
 */
PrincipalFrame3D principal_frame(const Eigen::Matrix3d &body_inertia);
} // namespace apple
