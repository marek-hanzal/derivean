#pragma once
#include "motion-gravity-interaction/schema/Interaction.hpp"
#include <cstddef>

namespace derivean::simulation::motion {
struct ScheduledInteraction {
    std::size_t first{};
    std::size_t second{};
    gravity::affine::Interaction result{};
};
} // namespace derivean::simulation::motion
