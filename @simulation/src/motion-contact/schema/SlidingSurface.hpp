#pragma once
#include "motion-contact/fn/ContactConstraints.hpp"
#include "motion-contact/schema/OpeningFace.hpp"
#include "motion-contact/schema/SlidingTurn.hpp"
#include <optional>

namespace derivean::simulation::motion {
struct SlidingSurface {
    std::array<std::size_t, 2> owners;
    std::array<std::size_t, 2> oppositeCorners;
    world::Vector3Double normal;
    std::optional<SlidingTurn> turn{};
    std::optional<OpeningFace> opening{};
    // Two departing corners leave one loaded point on the overlap.
    std::optional<OpeningFace> secondOpening{};
    bool transportInitialReaction{};
};
} // namespace derivean::simulation::motion
