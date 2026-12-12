#pragma once
#include "planet/schema/PlanetState.hpp"

namespace derivean::simulation::planet {
// Only a committed endpoint has a continuation. A diagnostic JSON observation cannot resume a run.
struct PlanetCheckpoint {
    PlanetState planet;
    std::uint64_t revision{1};
    std::uint64_t completedTicks{};
};
} // namespace derivean::simulation::planet
