#pragma once

#include "gpu/type/CompactPlanetCellSnapshot.hpp"
#include "simulation/type/CachedSurfaceRegion.hpp"
#include "simulation/type/CommittedSimulationEventLedger.hpp"
#include "simulation/type/FrameSubmissionRollbackSnapshot.hpp"
#include "simulation/type/PendingAsyncSurfaceCacheCapture.hpp"
#include "simulation/type/PersistentModifiedSurfaceSite.hpp"
#include "simulation/type/PlanetResetPersistenceBackup.hpp"
#include "simulation/type/ReplaySubmissionRollbackSnapshot.hpp"
#include "simulation/type/SurfaceAnchorInteriorColumn.hpp"
#include "simulation/type/VisitedSurfaceRegionHistory.hpp"
#include "time/type/SimulationClock.hpp"

#include <array>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::simulation {

struct PendingSurfaceReplayState {
    bool isActive = false;
    bool deferReplayWorkThisFrame = false; // Avoids stacking GPU replay steps onto a frame that already ran a blocking planet sync (#111)
    bool awaitingArrivalProbe = false;     // Defers SurfaceVoxels switch until authoritative GPU SurfaceProbe completes (#112)
    std::uint64_t replayEventCursor = 0ULL;
    std::uint64_t replayStartEventIndex = 0ULL;
    std::size_t replayEventRunIndexHint = 0U;
    std::size_t shiftHistoryCursor = 0U;
    std::size_t replayBaseShiftCount = 0U;
    std::size_t modificationHistoryCursor = 0U;
    engine::voxel::SurfaceAnchor replayAnchor{}; // Replay-owned historical anchor (#81)
    std::vector<RecordedSurfaceShift> replayShifts;
    std::vector<engine::voxel::SurfaceLocalModification> replayModifications;
    bool hasDepartureBoundaryLedger = false;
    std::uint64_t departureLedgerEventIndex = 0ULL;
    std::size_t departureLedgerShiftCount = 0U;
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> departureBoundaryLedger{};
    ReplaySubmissionRollbackSnapshot pendingSubmissionSnapshot{};
    SDL_GPUCommandBuffer* activeBudgetCommandBuffer = nullptr;
    std::uint32_t executedReplayEventsOnCommandBuffer = 0U;
    std::uint32_t executedPhysicsEventsOnCommandBuffer = 0U;
    std::uint32_t lastDispatchedPhysicsEventCount = 0U;
    std::uint32_t lastRecordedReplayEventCount = 0U;
    std::uint32_t lastRecordedReplayPhysicsEventCount = 0U;
    std::uint64_t lastDispatchedSteadyClockNanoseconds = 0ULL;
};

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
