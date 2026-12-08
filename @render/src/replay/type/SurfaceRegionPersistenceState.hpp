#pragma once

#include "replay/type/PendingSurfaceReplayState.hpp"
#include "gpu/type/CompactPlanetCellSnapshot.hpp"
#include "surface/cache/type/CachedSurfaceRegion.hpp"
#include "replay/type/CommittedSimulationEventLedger.hpp"
#include "frame/type/FrameSubmissionRollbackSnapshot.hpp"
#include "surface/cache/type/PendingAsyncSurfaceCacheCapture.hpp"
#include "surface/modification/type/PersistentModifiedSurfaceSite.hpp"
#include "surface/cache/type/PlanetResetPersistenceBackup.hpp"
#include "thermal/type/SurfaceAnchorInteriorColumn.hpp"
#include "replay/type/VisitedSurfaceRegionHistory.hpp"
#include "time/type/SimulationClock.hpp"

#include <array>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::simulation {

// Authoritative persistence state for surface landing transitions: committed timeline, hot 4-slot
// GPU snapshot LRU cache, compact eviction-recovery origin journals, deduplicated epoch-keyed
// planetary vertex snapshots (#107), and frame-budgeted replay state.
struct SurfaceRegionPersistenceState {
    CommittedSimulationEventLedger committedSimulationEvents{};
    std::uint64_t cachedOrbitalMacroEpoch = 0ULL;
    std::uint64_t activeSurfaceBufferMacroEpoch = 0ULL; // Epoch currently resident in active GPU surface buffer (#87)
    std::uint64_t activePlanetSnapshotEpoch = 0ULL;
    std::uint64_t lastCapturedPlanetCompletedStepCount = 0ULL;
    bool hasCapturedPlanetSynchronizedClock = false;
    derivean::simulation::time::SimulationClock lastCapturedPlanetSynchronizedClock{};
    double lastCapturedPlanetSyncedTimeSeconds = -1.0;
    std::unordered_map<std::uint64_t, engine::gpu::CompactPlanetCellSnapshot> recordedPlanetCellSnapshots;
    std::vector<CachedSurfaceRegion> surfaceRegionCache;
    std::vector<VisitedSurfaceRegionHistory> visitedRegionHistories;
    std::vector<PersistentModifiedSurfaceSite> persistentModifiedSites;
    std::uint64_t nextLocalModificationIdentifier = 0ULL;
    VisitedSurfaceRegionHistory activeRegionHistory{};
    PendingSurfaceReplayState replayState{};
    PendingAsyncSurfaceCacheCapture pendingAsyncCacheCapture{};
    FrameSubmissionRollbackSnapshot pendingFrameSubmissionSnapshot{};
    PlanetResetPersistenceBackup pendingPlanetResetPersistenceBackup{};
    std::uint32_t replayStepBudgetPerFrame = 5U;
    double smoothedMillisecondsPerPhysicsEvent = 2.5;
    std::array<double, 3> recentReplayMillisecondsPerPhysicsEventSamples{2.5, 2.5, 2.5};
    std::uint64_t completedReplayTimingSampleCount = 0ULL;
    std::uint64_t cacheAccessSequenceCounter = 0ULL;
};

} // namespace derivean::render::simulation
