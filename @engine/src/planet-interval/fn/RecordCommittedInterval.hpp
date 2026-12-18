#pragma once
#include <optional>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::planetInterval {
// Attach diagnostics to a completed physical candidate before its publication.
void recordCommittedInterval(const planetRun::Snapshot& before, planetRun::Snapshot& after,
                             std::optional<double> remapAllowanceJoules) noexcept;
} // namespace derivean::engine::planetInterval
