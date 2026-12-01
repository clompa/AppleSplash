#include "pressure_reactions.h"

namespace apple {
Impulse2D BodyPressureReaction::total() const {
    return {warm_start.linear + iterations.linear,
            warm_start.angular + iterations.angular,
            warm_start.applied_pairs + iterations.applied_pairs};
}

void PressureReactions::reset(const std::vector<RigidBody2D> &state) {
    // Each stage owns a separate ledger. Resetting clears old impulses and records
    // the reference point of the geometry actually used by this projection.
    bodies.assign(state.size(), {});
    for (std::size_t id = 0; id < state.size(); ++id)
        bodies[id].origin = state[id].position;
}

void PressureReactions::add(std::size_t body, const Vec2 &sample_position,
                            const Vec2 &impulse, PressureApplication source) {
    // A zero guess has no reaction. A negative pressure RELEASE is not zero and
    // must subtract its impulse rather than being clamped or counted twice.
    if (impulse.x() == 0.0 && impulse.y() == 0.0)
        return;
    auto &reaction = bodies.at(body);
    auto &sum = source == PressureApplication::WarmStart ? reaction.warm_start : reaction.iterations;
    sum.linear += impulse;
    sum.angular += cross2(sample_position - reaction.origin, impulse);
    ++sum.applied_pairs;
}
} // namespace apple
