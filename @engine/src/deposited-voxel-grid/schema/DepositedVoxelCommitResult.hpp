#pragma once

#include "history/schema/CausalEventBatch.hpp"

#include <cstddef>

namespace derivean::engine::depositedVoxelGrid {

struct DepositedVoxelCommitResult {
    std::size_t patchIndex = 0U;
    std::size_t historyBatchIndex = simulation::history::noLocalCauseEventIndex;
    bool emittedHistoryEvent = false;
};

} // namespace derivean::engine::depositedVoxelGrid
