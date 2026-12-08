#pragma once

#include "replay/type/SurfaceRegionPersistenceState.hpp"
#include "replay/type/ResidentReplayMemoryAccounting.hpp"
#include <cstddef>

namespace derivean::render::simulation {

// Computes complete resident memory accounting across every container owned by persistence (#137).
ResidentReplayMemoryAccounting computeResidentReplayMemoryAccounting(
    const SurfaceRegionPersistenceState& persistence
) noexcept;

// Computes total retained replay metadata bytes (committed event ledger, shifts, modifications,
// visited region records, planet snapshots, persistent site metadata, and rollback buffers, #107, #137).
std::size_t computeRetainedShiftHistoryBytes(const SurfaceRegionPersistenceState& persistence) noexcept;

} // namespace derivean::render::simulation
