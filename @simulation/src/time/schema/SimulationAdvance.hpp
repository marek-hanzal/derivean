#pragma once

#include "time/schema/SimulationClock.hpp"

#include <cstddef>
#include <limits>

namespace derivean::simulation::time {

// A wake-up has no duration. The caller supplies an absolute horizon and a
// work allowance. Each process owns its next physical boundary.
struct SimulationAdvance {
    SimulationClock target{};
    std::size_t stepBudget = std::numeric_limits<std::size_t>::max();
};

enum class SimulationProgress { CaughtUp, Pending, Cancelled, Rejected };

} // namespace derivean::simulation::time
