#pragma once

#include "simulation/type/CachedSurfaceRegion.hpp"
#include "simulation/type/CommittedSimulationEvent.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "simulation/type/VisitedSurfaceRegionHistory.hpp"

#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

struct PendingSurfaceReplayState {
    bool isActive = false;
    std::uint64_t replayEventCursor = 0ULL;
    std::uint64_t replayStartEventIndex = 0ULL;
    std::size_t shiftHistoryCursor = 0U;
    engine::voxel::SurfaceAnchor replayAnchor{}; // Replay-owned historical anchor (#81)
    SurfaceAnchorInteriorColumn replayInteriorColumn{};
    std::vector<RecordedSurfaceShift> replayShifts;
};

// Authoritative persistence state for surface landing transitions: committed timeline, hot 4-slot
// GPU snapshot LRU cache, compact eviction-recovery origin journals, and frame-budgeted replay state.
struct SurfaceRegionPersistenceState {
    std::vector<CommittedSimulationEvent> committedSimulationEvents;
    std::uint64_t cachedOrbitalMacroEpoch = 0ULL;
    std::uint64_t activeSurfaceBufferMacroEpoch = 0ULL; // Epoch currently resident in active GPU surface buffer (#87)
    SurfaceAnchorInteriorColumn activeSurfaceInteriorColumn{};
    std::vector<CachedSurfaceRegion> surfaceRegionCache;
    std::vector<VisitedSurfaceRegionHistory> visitedRegionHistories;
    VisitedSurfaceRegionHistory activeRegionHistory{};
    PendingSurfaceReplayState replayState{};
    std::uint32_t replayStepBudgetPerFrame = 8U;
    std::uint64_t cacheAccessSequenceCounter = 0ULL;
};

} // namespace derivean::render::simulation
