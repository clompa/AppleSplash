#pragma once
#include "types.h"

namespace apple {
/** Only stationary bodies are implemented at this stage.
 * Prescribed and dynamic motion will extend this enum with their integrators.
 */
enum class BodyMotion { Static };

/** Minimal 2D body pose. A body ID is its stable index in the owning body array.
 * position is the world location of the local origin [m], not necessarily a
 * center of mass. angle is the counterclockwise orientation [rad].
 * Physical mass, inertia and motion integration belong to later deliverables.
 */
struct RigidBody2D {
    Vec2 position{0.0, 0.0};
    double angle = 0.0;
    BodyMotion motion = BodyMotion::Static;
};
} // namespace apple
