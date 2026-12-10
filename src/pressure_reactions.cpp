#include "pressure_reactions.h"

namespace apple {
template <int D> Impulse<D> BodyPressureReaction<D>::total() const {
    return {warm_start.linear + iterations.linear,
            warm_start.angular + iterations.angular,
            warm_start.applied_pairs + iterations.applied_pairs};
}

template <int D> void PressureReactions<D>::reset(const std::vector<RigidBody<D>> &state) {
    // Each stage owns a separate ledger. Resetting clears old impulses and records
    // the reference point of the geometry actually used by this projection.
    bodies.assign(state.size(), {});
    for (std::size_t id = 0; id < state.size(); ++id)
        bodies[id].origin = state[id].position;
}

template <int D>
void PressureReactions<D>::add(std::size_t body, const Vec<D> &sample_position,
                               const Vec<D> &impulse, PressureApplication source) {
    // A zero guess has no reaction. A negative pressure RELEASE is not zero and
    // must subtract its impulse rather than being clamped or counted twice.
    // (All components exactly zero; -0.0 counts as zero, NaN does not, as before.)
    if ((impulse.array() == 0.0).all())
        return;
    auto &reaction = bodies.at(body);
    auto &sum = source == PressureApplication::WarmStart ? reaction.warm_start : reaction.iterations;
    sum.linear += impulse;
    sum.angular += cross(Vec<D>(sample_position - reaction.origin), impulse);
    ++sum.applied_pairs;
}

// Explicit instantiation for both dimensions.
template struct BodyPressureReaction<2>;
template struct PressureReactions<2>;
template struct BodyPressureReaction<3>;
template struct PressureReactions<3>;
} // namespace apple
