#include "replay/fn/CommitSurfaceReplayFrame.hpp"
#include "replay/fn/MeasureResidentReplayMemory.hpp"
#include "replay/fn/CompactSurfaceShiftHistory.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include <algorithm>
#include <utility>

namespace derivean::render::simulation {

void compactCommittedSimulationEventLedger(SurfaceRegionPersistenceState& persistence) noexcept {
    // A cancelled frame can truncate appended events, so the existing runs must survive intact until submission.
    if (persistence.pendingFrameSubmissionSnapshot.isValid) {
        return;
    }
    const std::uint64_t totalEventCount =
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    std::uint64_t minimumRetainedEventIndex = totalEventCount;

    if (persistence.replayState.isActive) {
        minimumRetainedEventIndex = std::min(minimumRetainedEventIndex, persistence.replayState.replayEventCursor);
        minimumRetainedEventIndex =
            std::min(minimumRetainedEventIndex, persistence.replayState.replayStartEventIndex);
        if (persistence.replayState.pendingSubmissionSnapshot.isValid) {
            minimumRetainedEventIndex = std::min(
                minimumRetainedEventIndex,
                persistence.replayState.pendingSubmissionSnapshot.replayEventCursor
            );
        }
    }
    if (persistence.pendingAsyncCacheCapture.isActive) {
        minimumRetainedEventIndex =
            std::min(minimumRetainedEventIndex, persistence.pendingAsyncCacheCapture.savedCompletedStepCount);
    }
    for (const CachedSurfaceRegion& cachedRegion : persistence.surfaceRegionCache) {
        if (cachedRegion.hasValidSnapshot) {
            minimumRetainedEventIndex = std::min(minimumRetainedEventIndex, cachedRegion.savedCompletedStepCount);
        }
    }
    minimumRetainedEventIndex =
        std::min(minimumRetainedEventIndex, persistence.activeRegionHistory.creationEventIndex);
    for (const VisitedSurfaceRegionHistory& visitedHistory : persistence.visitedRegionHistories) {
        minimumRetainedEventIndex = std::min(minimumRetainedEventIndex, visitedHistory.creationEventIndex);
    }
    for (const PersistentModifiedSurfaceSite& persistentSite : persistence.persistentModifiedSites) {
        minimumRetainedEventIndex = std::min(minimumRetainedEventIndex, persistentSite.creationEventIndex);
    }

    pruneCommittedSimulationEventLedgerPrefix(persistence.committedSimulationEvents, minimumRetainedEventIndex);
    enforceCommittedSimulationEventLedgerRunBound(persistence.committedSimulationEvents, totalEventCount);
}

void commitPendingFrameSubmission(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence
) noexcept {
    const auto& pendingFrame = persistence.pendingFrameSubmissionSnapshot;
    const bool appendedLiveShift = pendingFrame.isValid &&
        persistence.activeRegionHistory.appliedShifts.size() > pendingFrame.activeRegionAppliedShiftCount;
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        persistence.pendingPlanetResetPersistenceBackup = PlanetResetPersistenceBackup{};
    }
    // Rebase before pruning events. The new origin can depend on the clock of the last event before the shift.
    if (appendedLiveShift) {
        persistence.activeRegionHistory.hasDepartureBoundaryLedger = false;
        compactActiveRegionShiftHistoryIfFullyEvicted(persistence, &resources);
    }
    compactCommittedSimulationEventLedger(persistence);
}

} // namespace derivean::render::simulation
