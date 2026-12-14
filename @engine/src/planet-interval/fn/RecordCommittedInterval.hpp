#pragma once
#include "calculation-execution/schema/ExecutionCounts.hpp"
#include <optional>

namespace derivean::world {
struct MaterialFields;
}

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::planetInterval {
// Attach diagnostics to a completed physical candidate before its publication.
// motionStart borrows the final start partition after any S09e repair, before the first accepted drift.
void recordCommittedInterval(const planetRun::Snapshot& before, planetRun::Snapshot& after,
                             const execution::ExecutionCounts& counts, std::optional<double> remapAllowanceJoules,
                             const world::MaterialFields* motionStart = nullptr) noexcept;
} // namespace derivean::engine::planetInterval
