#pragma once

#include "history/schema/HistoryEventRecord.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::history {

inline constexpr std::size_t noLocalCauseEventIndex = std::numeric_limits<std::size_t>::max();

// One staged causal event prepared by a physics domain before single-writer atomic batch commit.
struct LocalCausalEventEntry {
    HistoryEventRecord record{};
    std::size_t localCauseIndex = noLocalCauseEventIndex;
    std::uint64_t stableLocalKey = 0U;
    bool mandatory = true;
};

// Typed local causal event batch committed atomically into CausalHistoryLedger with deterministic ordering.
struct CausalEventBatch {
    std::vector<LocalCausalEventEntry> entries{};

    [[nodiscard]] bool empty() const noexcept {
        return entries.empty();
    }

    void clear() noexcept {
        entries.clear();
    }
};

// Assigned global monotonic identifiers (indexed identically to CausalEventBatch::entries) after atomic commit.
struct CommittedEventBatchResult {
    std::uint64_t publishSequence = 0U;
    std::vector<std::uint64_t> assignedEventIdentifiers{};
    std::size_t skippedOptionalEventCount = 0U;
};

} // namespace derivean::simulation::history
