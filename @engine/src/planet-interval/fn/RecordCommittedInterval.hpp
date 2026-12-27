#pragma once

#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-interval/schema/CommittedInterval.hpp"

#include <cstddef>
#include <optional>

namespace derivean::engine::planetInterval {

// Build committed interval endpoint balance diagnostics without depending on planet-run snapshots.
[[nodiscard]] std::optional<CommittedInterval> buildCommittedInterval(
    const Revision& before, const Revision& after, std::size_t materialVolumesBefore, std::size_t materialVolumesAfter,
    const simulation::planetColumns::PlanetColumnBalance& beforeBalance,
    const simulation::planetColumns::PlanetColumnBalance& afterBalance) noexcept;

} // namespace derivean::engine::planetInterval
