#pragma once
#include "calculation-execution/schema/ExecutionCounts.hpp"

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::planetInterval {
// Attach diagnostics to a completed physical candidate before its publication.
void recordCommittedInterval(const planetRun::Snapshot& before, planetRun::Snapshot& after,
                             const execution::ExecutionCounts& counts) noexcept;
} // namespace derivean::engine::planetInterval
