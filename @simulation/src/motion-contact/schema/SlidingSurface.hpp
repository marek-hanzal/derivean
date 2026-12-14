#pragma once
#include "motion-contact/fn/ContactConstraints.hpp"

namespace derivean::simulation::motion {
struct SlidingSurface {
    std::array<std::size_t, 2> owners;
    std::array<std::size_t, 2> oppositeCorners;
    world::Vector3Double normal;
};
} // namespace derivean::simulation::motion
