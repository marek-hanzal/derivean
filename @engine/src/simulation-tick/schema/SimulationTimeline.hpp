#pragma once

#include "time/schema/SimulationClock.hpp"

#include <cstdint>

namespace derivean::engine {

// One writer per world. An accepted tick owns its endpoint until completion
// or an explicit world reset. Internal progress never publishes state.
struct SimulationTimeline {
    simulation::time::SimulationClock confirmedClock{};
    simulation::time::SimulationClock targetClock{};
    std::uint64_t acceptedTicks = 0;
    std::uint64_t completedTicks = 0;
};

} // namespace derivean::engine
