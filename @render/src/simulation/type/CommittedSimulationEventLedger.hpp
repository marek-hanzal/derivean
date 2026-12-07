#pragma once

#include "simulation/type/CommittedSimulationEventRun.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

// Bounded run-length encoded timeline of committed GPU simulation events (#137).
// Logical event indices monotonically span [0, totalCommittedEventCount), while retained runs cover
// [retainedStartEventIndex, totalCommittedEventCount) with O(1) coalescing append, O(log R) lookup,
// lossless unused-prefix pruning, and hard run-count bounding.
struct CommittedSimulationEventLedger {
    static constexpr std::size_t kDefaultMaximumRetainedEventRuns = 4096U;

    std::vector<CommittedSimulationEventRun> eventRuns;
    std::uint64_t retainedStartEventIndex = 0ULL;
    std::uint64_t totalCommittedEventCount = 0ULL;
    std::size_t maximumRetainedEventRuns = kDefaultMaximumRetainedEventRuns;
};

} // namespace derivean::render::simulation
