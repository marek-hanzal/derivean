// Cohesive frame-budgeted surface replay, shared command-buffer & adaptive paused physics time-budgeting (#130), split-clock event interval replay (#132), bounded run-length ledger playback (#137), submission-committed departure boundary ledger restoration, and arrival probe finalization (850 lines).
#include "replay/fn/SurfaceRegionReplay.hpp"

#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/DispatchSurfaceStep.hpp"
#include "surface/fn/DispatchSurfaceShift.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "surface/modification/fn/SurfaceModificationDispatch.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>

namespace derivean::render::simulation {

namespace {

double computeReplayProgressFraction(const SurfaceRegionPersistenceState& persistence) noexcept {
    const auto& replay = persistence.replayState;
    const std::uint64_t totalEvents = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    const bool allEventsReplayed = replay.replayEventCursor >= totalEvents;
    const bool allDueShiftsReplayed =
        replay.shiftHistoryCursor >= replay.replayShifts.size() ||
        replay.replayShifts[replay.shiftHistoryCursor].eventIndex > totalEvents;
    const bool allDueModificationsReplayed =
        replay.modificationHistoryCursor >= replay.replayModifications.size() ||
        replay.replayModifications[replay.modificationHistoryCursor].appliedEventIndex > totalEvents;
    if (allEventsReplayed && allDueShiftsReplayed && allDueModificationsReplayed) {
        return 0.99;
    }
    const std::uint64_t totalEventWork =
        (totalEvents > replay.replayStartEventIndex) ? (totalEvents - replay.replayStartEventIndex) : 0ULL;
    const std::uint64_t completedEventWork =
        (replay.replayEventCursor > replay.replayStartEventIndex)
            ? (replay.replayEventCursor - replay.replayStartEventIndex)
            : 0ULL;
    const std::uint64_t totalWork = std::max<std::uint64_t>(
        1ULL,
        totalEventWork + static_cast<std::uint64_t>(replay.replayShifts.size()) +
            static_cast<std::uint64_t>(replay.replayModifications.size())
    );
    const std::uint64_t completedWork =
        completedEventWork + static_cast<std::uint64_t>(replay.shiftHistoryCursor) +
        static_cast<std::uint64_t>(replay.modificationHistoryCursor);
    return std::clamp(static_cast<double>(completedWork) / static_cast<double>(totalWork), 0.0, 0.99);
}

std::uint64_t currentSteadyClockNanoseconds() noexcept {
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now().time_since_epoch()
        ).count()
    );
}

bool compositeMissingPersistentSitesBeforeArrivalProbe(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (persistence.persistentModifiedSites.empty()) {
        return true;
    }
    const std::uint64_t currentEventIndex = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    if (!doesAnchorNeedPersistentSiteCompositing(
            persistence, worldState, worldState.surfaceAnchor, currentEventIndex, false
        )) {
        return true;
    }
    if (resources.gpuDevice == nullptr) {
        return false;
    }
    std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> savedStates;
    std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> savedModificationCounts;
    savedStates.reserve(persistence.persistentModifiedSites.size());
    savedModificationCounts.reserve(persistence.persistentModifiedSites.size());
    for (const auto& site : persistence.persistentModifiedSites) {
        savedStates.push_back(site.domainMaterializationState);
        savedModificationCounts.push_back(site.materializedModificationCountPerDomain);
    }
    auto restoreMaterializationStates = [&]() noexcept {
        const std::size_t restoreCount = std::min(savedStates.size(), persistence.persistentModifiedSites.size());
        for (std::size_t siteIndex = 0U; siteIndex < restoreCount; ++siteIndex) {
            persistence.persistentModifiedSites[siteIndex].domainMaterializationState = savedStates[siteIndex];
            persistence.persistentModifiedSites[siteIndex].materializedModificationCountPerDomain =
                savedModificationCounts[siteIndex];
        }
    };
    if (!preparePersistentModifiedSitesForAnchor(
            resources, persistence, worldState, worldState.surfaceAnchor, currentEventIndex, false
        )) {
        restoreMaterializationStates();
        return false;
    }
    SDL_GPUCommandBuffer* compositeCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (compositeCommandBuffer == nullptr) {
        restoreMaterializationStates();
        return false;
    }
    const auto previousSurfaceIndex = resources.activeSurfaceBufferIndex;
    const auto previousLedgerIndex = resources.activeDomainBoundaryLedgerBufferIndex;
    const auto previousProtectedSurfaceIndex = resources.protectedPreRecordSurfaceBufferIndex;
    const auto previousProtectedLedgerIndex = resources.protectedPreRecordDomainBoundaryLedgerBufferIndex;
    resources.protectedPreRecordSurfaceBufferIndex = previousSurfaceIndex;
    resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = previousLedgerIndex;
    const auto rollbackComposition = [&]() noexcept {
        if (resources.failedSurfaceWriteCommandBuffer == compositeCommandBuffer) {
            resources.failedSurfaceWriteCommandBuffer = nullptr;
        }
        resources.activeSurfaceBufferIndex = previousSurfaceIndex;
        resources.activeDomainBoundaryLedgerBufferIndex = previousLedgerIndex;
        resources.protectedPreRecordSurfaceBufferIndex = previousProtectedSurfaceIndex;
        resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = previousProtectedLedgerIndex;
        restoreMaterializationStates();
    };
    if (!compositePersistentModifiedSitesOnCommandBuffer(
            compositeCommandBuffer, resources, persistence, worldState, worldState.surfaceAnchor, false, currentEventIndex
        )) {
        SDL_CancelGPUCommandBuffer(compositeCommandBuffer);
        rollbackComposition();
        return false;
    }
    SDL_GPUFence* compositeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(compositeCommandBuffer);
    if (compositeFence == nullptr) {
        rollbackComposition();
        return false;
    }
    SDL_WaitForGPUFences(resources.gpuDevice, true, &compositeFence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, compositeFence);

    // Keep independently committed domains in the outer frame's rollback state even if the arrival probe fails.
    auto& frameSnapshot = persistence.pendingFrameSubmissionSnapshot;
    if (frameSnapshot.isValid && frameSnapshot.worldState == &worldState) {
        frameSnapshot.activeSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
        frameSnapshot.activeDomainBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
        resources.protectedPreRecordSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
        resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
        const std::size_t recordedSiteCount = std::min(
            savedStates.size(), frameSnapshot.persistentSiteMaterializationStates.size()
        );
        for (std::size_t siteIndex = 0; siteIndex < recordedSiteCount; ++siteIndex) {
            const auto& site = persistence.persistentModifiedSites[siteIndex];
            for (std::size_t domainIndex = 0; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                const auto domainState = site.domainMaterializationState[domainIndex];
                const auto modificationCount = site.materializedModificationCountPerDomain[domainIndex];
                if (domainState != savedStates[siteIndex][domainIndex] ||
                    modificationCount != savedModificationCounts[siteIndex][domainIndex]) {
                    frameSnapshot.persistentSiteMaterializationStates[siteIndex][domainIndex] = domainState;
                    frameSnapshot.persistentSiteMaterializedModificationCounts[siteIndex][domainIndex] = modificationCount;
                }
            }
        }
    } else {
        resources.protectedPreRecordSurfaceBufferIndex = previousProtectedSurfaceIndex;
        resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = previousProtectedLedgerIndex;
    }
    return true;
}

// Adaptive paused physics budget (#130): heavy surface physics steps (~1.9 ms each on D3D12)
// are budgeted against a tight GPU time target (leaving > 25 ms headroom below 30 ms for Windows
// WDDM preemption quanta and desktop UI), while lightweight shifts (~0.55 ms) retain full
// maximumReplayEvents and live unpaused replay retains full maximumReplayEvents so catch-up
// strictly outpaces incoming steps.
std::uint32_t computeMaximumPhysicsEventsForPausedFrame(
    const SurfaceRegionPersistenceState& persistence,
    std::uint32_t maximumReplayEvents
) noexcept {
    if (maximumReplayEvents <= 1U) {
        return maximumReplayEvents;
    }
    const double targetPausedGpuMilliseconds =
        persistence.pendingAsyncCacheCapture.isActive ? 3.2 : 4.2;
    const double estimatedMillisecondsPerEvent =
        std::max(persistence.smoothedMillisecondsPerPhysicsEvent, 0.25);
    const std::uint32_t adaptiveBudget = static_cast<std::uint32_t>(
        std::floor(targetPausedGpuMilliseconds / estimatedMillisecondsPerEvent)
    );
    return std::clamp(adaptiveBudget, 1U, maximumReplayEvents);
}

} // namespace

void recordCompletedReplayFrameDuration(
    SurfaceRegionPersistenceState& persistence,
    std::uint32_t physicsEventCount,
    double elapsedMilliseconds
) noexcept {
    if (physicsEventCount > 0U && elapsedMilliseconds > 0.05) {
        const double measuredMillisecondsPerEvent = std::clamp(
            elapsedMilliseconds / static_cast<double>(physicsEventCount),
            0.25,
            25.0
        );
        const std::size_t ringSlotIndex = static_cast<std::size_t>(
            persistence.completedReplayTimingSampleCount %
            persistence.recentReplayMillisecondsPerPhysicsEventSamples.size()
        );
        persistence.recentReplayMillisecondsPerPhysicsEventSamples[ringSlotIndex] = measuredMillisecondsPerEvent;
        persistence.completedReplayTimingSampleCount += 1ULL;

        // Median-of-3 pre-filter rejects isolated single-frame OS/WDDM preemption glitches while
        // preserving immediate responsiveness to sustained GPU load changes (#130).
        double filteredMillisecondsPerEvent = measuredMillisecondsPerEvent;
        if (persistence.completedReplayTimingSampleCount >= 3ULL) {
            std::array<double, 3> sortedSamples = persistence.recentReplayMillisecondsPerPhysicsEventSamples;
            if (sortedSamples[0] > sortedSamples[1]) {
                std::swap(sortedSamples[0], sortedSamples[1]);
            }
            if (sortedSamples[1] > sortedSamples[2]) {
                std::swap(sortedSamples[1], sortedSamples[2]);
            }
            if (sortedSamples[0] > sortedSamples[1]) {
                std::swap(sortedSamples[0], sortedSamples[1]);
            }
            filteredMillisecondsPerEvent = sortedSamples[1];
        }
        persistence.smoothedMillisecondsPerPhysicsEvent =
            0.65 * persistence.smoothedMillisecondsPerPhysicsEvent + 0.35 * filteredMillisecondsPerEvent;
    }
}

void commitPendingReplaySubmission(SurfaceRegionPersistenceState& persistence) noexcept {
    auto& replay = persistence.replayState;
    replay.pendingSubmissionSnapshot = ReplaySubmissionRollbackSnapshot{};
    replay.activeBudgetCommandBuffer = nullptr;
    replay.executedReplayEventsOnCommandBuffer = 0U;
    replay.executedPhysicsEventsOnCommandBuffer = 0U;
}

void rollbackPendingReplaySubmission(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* worldState
) noexcept {
    auto& replay = persistence.replayState;
    replay.activeBudgetCommandBuffer = nullptr;
    replay.executedReplayEventsOnCommandBuffer = 0U;
    replay.executedPhysicsEventsOnCommandBuffer = 0U;
    replay.lastDispatchedPhysicsEventCount = 0U;
    replay.lastRecordedReplayEventCount = 0U;
    replay.lastRecordedReplayPhysicsEventCount = 0U;
    replay.lastDispatchedSteadyClockNanoseconds = 0ULL;
    const ReplaySubmissionRollbackSnapshot& snapshot = replay.pendingSubmissionSnapshot;
    if (!snapshot.isValid) {
        return;
    }
    replay.deferReplayWorkThisFrame = snapshot.deferReplayWorkThisFrame;
    replay.awaitingArrivalProbe = snapshot.awaitingArrivalProbe;
    replay.replayEventCursor = snapshot.replayEventCursor;
    replay.replayEventRunIndexHint = 0U;
    replay.shiftHistoryCursor = snapshot.shiftHistoryCursor;
    replay.modificationHistoryCursor = snapshot.modificationHistoryCursor;
    replay.replayAnchor = snapshot.replayAnchor;
    replay.hasDepartureBoundaryLedger = snapshot.hasDepartureBoundaryLedger;
    resources.activeSurfaceBufferIndex = snapshot.activeSurfaceBufferIndex;
    resources.activeDomainBoundaryLedgerBufferIndex = snapshot.activeDomainBoundaryLedgerBufferIndex;
    resources.activeSurfaceAnchorInteriorBufferIndex = snapshot.activeSurfaceAnchorInteriorBufferIndex;
    resources.domainShiftRemainderEastMeters = snapshot.domainShiftRemainderEastMeters;
    resources.domainShiftRemainderNorthMeters = snapshot.domainShiftRemainderNorthMeters;
    const std::size_t restoreSiteCount = std::min(
        snapshot.persistentSiteMaterializationStates.size(),
        persistence.persistentModifiedSites.size()
    );
    for (std::size_t siteIndex = 0U; siteIndex < restoreSiteCount; ++siteIndex) {
        persistence.persistentModifiedSites[siteIndex].domainMaterializationState =
            snapshot.persistentSiteMaterializationStates[siteIndex];
        if (siteIndex < snapshot.persistentSiteMaterializedModificationCounts.size()) {
            persistence.persistentModifiedSites[siteIndex].materializedModificationCountPerDomain =
                snapshot.persistentSiteMaterializedModificationCounts[siteIndex];
        }
    }
    if (worldState != nullptr) {
        worldState->pendingSurfaceTransition.isReplayInProgress = snapshot.isReplayInProgress;
        worldState->pendingSurfaceTransition.replayProgressFraction = snapshot.replayProgressFraction;
        worldState->activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    }
    replay.pendingSubmissionSnapshot = ReplaySubmissionRollbackSnapshot{};
}

bool completePendingArrivalProbeIfReady(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) noexcept {
    auto& replay = persistence.replayState;
    if (!replay.isActive) {
        return false;
    }
    if (replay.pendingSubmissionSnapshot.isValid) {
        // Never finalize arrival while the command buffer carrying replay work or departure ledger
        // restoration has not yet been committed with a non-null GPU fence (#107).
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction =
            replay.pendingSubmissionSnapshot.replayProgressFraction;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return false;
    }
    if (!replay.awaitingArrivalProbe) {
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = computeReplayProgressFraction(persistence);
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return false;
    }
    const std::uint64_t totalEvents = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    const bool allEventsReplayed = replay.replayEventCursor >= totalEvents;
    const bool allDueShiftsReplayed =
        replay.shiftHistoryCursor >= replay.replayShifts.size() ||
        replay.replayShifts[replay.shiftHistoryCursor].eventIndex > totalEvents;
    const bool allDueModificationsReplayed =
        replay.modificationHistoryCursor >= replay.replayModifications.size() ||
        replay.replayModifications[replay.modificationHistoryCursor].appliedEventIndex > totalEvents;
    if (!allEventsReplayed || !allDueShiftsReplayed || !allDueModificationsReplayed || replay.hasDepartureBoundaryLedger) {
        replay.awaitingArrivalProbe = false;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = computeReplayProgressFraction(persistence);
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return false;
    }
    if (!compositeMissingPersistentSitesBeforeArrivalProbe(resources, persistence, worldState)) {
        return false;
    }
    if (!publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
        return false;
    }
    replay.isActive = false;
    replay.awaitingArrivalProbe = false;
    replay.pendingSubmissionSnapshot = ReplaySubmissionRollbackSnapshot{};
    worldState.pendingSurfaceTransition.isReplayInProgress = false;
    worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    return true;
}

void advanceReplayBudgetOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t maximumReplayEvents,
    bool isPausedReplayFrame
) {
    auto& replay = persistence.replayState;
    if (!replay.isActive || commandBuffer == nullptr) {
        return;
    }
    if (replay.pendingSubmissionSnapshot.isValid &&
        replay.pendingSubmissionSnapshot.commandBuffer != commandBuffer) {
        // Refuse to encode a second replay batch on a new command buffer until the previous replay
        // command buffer is explicitly committed or rolled back (#107).
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction =
            replay.pendingSubmissionSnapshot.replayProgressFraction;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return;
    }
    if (replay.deferReplayWorkThisFrame) {
        replay.deferReplayWorkThisFrame = false;
        replay.activeBudgetCommandBuffer = commandBuffer;
        replay.executedReplayEventsOnCommandBuffer = maximumReplayEvents;
        replay.executedPhysicsEventsOnCommandBuffer = maximumReplayEvents;
        replay.lastRecordedReplayEventCount = 0U;
        replay.lastRecordedReplayPhysicsEventCount = 0U;
        replay.lastDispatchedPhysicsEventCount = 0U;
        replay.lastDispatchedSteadyClockNanoseconds = 0ULL;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return;
    }

    ReplaySubmissionRollbackSnapshot preRecordSnapshot{};
    if (!replay.pendingSubmissionSnapshot.isValid) {
        preRecordSnapshot.isValid = true;
        preRecordSnapshot.commandBuffer = commandBuffer;
        preRecordSnapshot.deferReplayWorkThisFrame = replay.deferReplayWorkThisFrame;
        preRecordSnapshot.awaitingArrivalProbe = replay.awaitingArrivalProbe;
        preRecordSnapshot.replayEventCursor = replay.replayEventCursor;
        preRecordSnapshot.shiftHistoryCursor = replay.shiftHistoryCursor;
        preRecordSnapshot.modificationHistoryCursor = replay.modificationHistoryCursor;
        preRecordSnapshot.replayAnchor = replay.replayAnchor;
        preRecordSnapshot.hasDepartureBoundaryLedger = replay.hasDepartureBoundaryLedger;
        preRecordSnapshot.activeSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
        preRecordSnapshot.activeDomainBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
        preRecordSnapshot.activeSurfaceAnchorInteriorBufferIndex = resources.activeSurfaceAnchorInteriorBufferIndex;
        preRecordSnapshot.domainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
        preRecordSnapshot.domainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
        preRecordSnapshot.isReplayInProgress = worldState.pendingSurfaceTransition.isReplayInProgress;
        preRecordSnapshot.replayProgressFraction = worldState.pendingSurfaceTransition.replayProgressFraction;
        preRecordSnapshot.persistentSiteMaterializationStates.reserve(persistence.persistentModifiedSites.size());
        preRecordSnapshot.persistentSiteMaterializedModificationCounts.reserve(
            persistence.persistentModifiedSites.size()
        );
        for (const auto& site : persistence.persistentModifiedSites) {
            preRecordSnapshot.persistentSiteMaterializationStates.push_back(site.domainMaterializationState);
            preRecordSnapshot.persistentSiteMaterializedModificationCounts.push_back(
                site.materializedModificationCountPerDomain
            );
        }
    }

    const std::uint64_t totalEvents = computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    const std::uint32_t maximumPhysicsEventsThisFrame = isPausedReplayFrame
        ? computeMaximumPhysicsEventsForPausedFrame(persistence, maximumReplayEvents)
        : maximumReplayEvents;

    // Share one replay event budget and timing denominator across all microsteps recorded onto the
    // same command buffer so a multi-microstep desktop frame never multiplies replay work (#130).
    if (replay.activeBudgetCommandBuffer != commandBuffer) {
        replay.activeBudgetCommandBuffer = commandBuffer;
        replay.executedReplayEventsOnCommandBuffer = 0U;
        replay.executedPhysicsEventsOnCommandBuffer = 0U;
        replay.lastDispatchedPhysicsEventCount = 0U;
        replay.lastRecordedReplayEventCount = 0U;
        replay.lastRecordedReplayPhysicsEventCount = 0U;
        replay.lastDispatchedSteadyClockNanoseconds = 0ULL;
    }

    bool recordedReplayGpuWork = false;

    // The short replay can record without an outer frame. Keep its original slots protected
    // across repeated recordings on the same command buffer, just as a desktop frame does.
    const auto previousProtectedSurfaceIndex = resources.protectedPreRecordSurfaceBufferIndex;
    const auto previousProtectedLedgerIndex = resources.protectedPreRecordDomainBoundaryLedgerBufferIndex;
    const auto previousProtectedInteriorIndex = resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex;
    const auto& replayRollback = replay.pendingSubmissionSnapshot.isValid ? replay.pendingSubmissionSnapshot : preRecordSnapshot;
    if (previousProtectedSurfaceIndex == GpuSimulationResources::kSurfaceBufferSlotCount) {
        resources.protectedPreRecordSurfaceBufferIndex = replayRollback.activeSurfaceBufferIndex;
    }
    if (previousProtectedLedgerIndex == GpuSimulationResources::kDomainBoundaryLedgerBufferSlotCount) {
        resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = replayRollback.activeDomainBoundaryLedgerBufferIndex;
    }
    if (previousProtectedInteriorIndex == GpuSimulationResources::kSurfaceAnchorInteriorBufferSlotCount) {
        resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex = replayRollback.activeSurfaceAnchorInteriorBufferIndex;
    }

    auto restoreDepartureLedgerIfReached = [&]() noexcept -> bool {
        if (!replay.hasDepartureBoundaryLedger ||
            replay.replayEventCursor != replay.departureLedgerEventIndex ||
            replay.shiftHistoryCursor != replay.departureLedgerShiftCount) {
            return true;
        }
        if (replay.modificationHistoryCursor < replay.replayModifications.size()) {
            const auto& nextModification = replay.replayModifications[replay.modificationHistoryCursor];
            if (nextModification.appliedEventIndex <= replay.replayEventCursor &&
                nextModification.appliedShiftCount <= replay.replayBaseShiftCount + replay.shiftHistoryCursor) {
                return true;
            }
        }
        const std::uint32_t departureLedgerByteCount =
            engine::gpu::gpuSurfaceDomainCount * static_cast<std::uint32_t>(sizeof(SurfaceDomainLedgerEntry));
        const auto activeLedgerIndex = resources.activeDomainBoundaryLedgerBufferIndex;
        const auto targetLedgerIndex = activeLedgerIndex == resources.protectedPreRecordDomainBoundaryLedgerBufferIndex
            ? selectWritableDomainBoundaryLedgerBufferIndex(resources)
            : activeLedgerIndex;
        if (!uploadBufferWithinCommandBuffer(
                resources.gpuDevice,
                commandBuffer,
                resources.domainBoundaryLedgerBuffers[targetLedgerIndex],
                resources.ledgerUploadStagingBuffer,
                replay.departureBoundaryLedger.data(),
                departureLedgerByteCount,
                false
            )) {
            return false;
        }
        resources.activeDomainBoundaryLedgerBufferIndex = targetLedgerIndex;
        replay.hasDepartureBoundaryLedger = false;
        recordedReplayGpuWork = true;
        return true;
    };

    if (restoreDepartureLedgerIfReached()) {
        // Budget recorded surface shifts alongside simulation events (#74) so arbitrarily long same-epoch
        // shift histories (evicted sites or queued redirects) never drain unboundedly inside one frame.
        // Every replayed event uses replay.replayAnchor rather than worldState.surfaceAnchor (#81).
        while (replay.executedReplayEventsOnCommandBuffer < maximumReplayEvents) {
            if (replay.modificationHistoryCursor < replay.replayModifications.size()) {
                const auto& recordedModification = replay.replayModifications[replay.modificationHistoryCursor];
                if (recordedModification.appliedEventIndex <= replay.replayEventCursor &&
                    recordedModification.appliedShiftCount <= replay.replayBaseShiftCount + replay.shiftHistoryCursor) {
                    if (!dispatchApplySurfaceLocalModification(
                            commandBuffer,
                            resources,
                            worldState.planetConfiguration,
                            persistence.activeRegionHistory.creationPrimaryMaterial,
                            replay.replayAnchor,
                            recordedModification
                        )) {
                        break;
                    }
                    markLocalModificationMaterializedOnAnchor(
                        persistence,
                        worldState,
                        replay.replayAnchor,
                        recordedModification.modificationIdentifier,
                        replay.replayEventCursor
                    );
                    ++replay.modificationHistoryCursor;
                    ++replay.executedReplayEventsOnCommandBuffer;
                    recordedReplayGpuWork = true;
                    if (!restoreDepartureLedgerIfReached()) {
                        break;
                    }
                    continue;
                }
            }

            if (replay.shiftHistoryCursor < replay.replayShifts.size() &&
                replay.replayShifts[replay.shiftHistoryCursor].eventIndex <= replay.replayEventCursor) {
                const RecordedSurfaceShift& recordedShift = replay.replayShifts[replay.shiftHistoryCursor];
                const bool shiftNeedsSiteComposite = doesAnchorNeedPersistentSiteCompositing(
                    persistence, worldState, recordedShift.targetAnchor, replay.replayEventCursor, false
                );
                if (shiftNeedsSiteComposite) {
                    if (recordedReplayGpuWork) {
                        // Submit prior replay work on this command buffer before blocking site evolution (#113).
                        break;
                    }
                    if (!preparePersistentModifiedSitesForAnchor(
                            resources,
                            persistence,
                            worldState,
                            recordedShift.targetAnchor,
                            replay.replayEventCursor,
                            false
                        )) {
                        break;
                    }
                }
                const engine::gpu::GpuCrustReliefParams replayCrustRelief =
                    engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, recordedShift.targetAnchor);
                engine::gpu::SurfacePlanetSpatialPatch reconstructedPatch{};
                if (recordedShift.hasSpatialPatch) {
                    reconstructedPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
                        worldState.planetGrid,
                        worldState.planetConfiguration,
                        recordedShift.targetAnchor,
                        recordedShift.planetSnapshotEpoch,
                        persistence.recordedPlanetCellSnapshots
                    );
                }
                const SurfaceAnchorInteriorColumn* targetInteriorColumnPointer =
                    recordedShift.updatesInteriorColumn ? &recordedShift.targetInteriorColumn : nullptr;
                const double fallbackFloorTemperatureKelvin =
                    worldState.planetConfiguration.enableRadiativeCoolingToSpace
                        ? std::min(
                              worldState.planetConfiguration.minimumTemperatureKelvin,
                              worldState.planetConfiguration.spaceBackgroundTemperatureKelvin
                          )
                        : worldState.planetConfiguration.minimumTemperatureKelvin;
                const auto savedDomainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
                const auto savedDomainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
                if (!dispatchSurfaceShift(
                        commandBuffer,
                        resources,
                        recordedShift.deltaEastMeters,
                        recordedShift.deltaNorthMeters,
                        recordedShift.planetFallbackState,
                        recordedShift.planetFallbackSpecificEnthalpyEquivalentKelvin,
                        recordedShift.planetThermalColumnDepthMeters,
                        reconstructedPatch.hasSpatialSamples ? &reconstructedPatch : nullptr,
                        &replayCrustRelief,
                        targetInteriorColumnPointer,
                        fallbackFloorTemperatureKelvin
                    )) {
                    resources.domainShiftRemainderEastMeters = savedDomainShiftRemainderEastMeters;
                    resources.domainShiftRemainderNorthMeters = savedDomainShiftRemainderNorthMeters;
                    break;
                }
                replay.replayAnchor = recordedShift.targetAnchor;
                ++replay.shiftHistoryCursor;
                ++replay.executedReplayEventsOnCommandBuffer;
                recordedReplayGpuWork = true;
                if (!compositePersistentModifiedSitesOnCommandBuffer(
                        commandBuffer,
                        resources,
                        persistence,
                        worldState,
                        recordedShift.targetAnchor,
                        false,
                        replay.replayEventCursor
                    )) {
                    // Shift is already recorded onto commandBuffer; keep cursor advanced so the shift is
                    // never double-applied, while unmaterialized sites retry compositing on subsequent shifts/arrival (#113).
                    if (!restoreDepartureLedgerIfReached()) {
                        break;
                    }
                    break;
                }
                if (!restoreDepartureLedgerIfReached()) {
                    break;
                }
                continue;
            }

            if (replay.replayEventCursor < totalEvents) {
                if (replay.replayEventCursor < persistence.committedSimulationEvents.retainedStartEventIndex) {
                    replay.replayEventCursor =
                        std::min(totalEvents, persistence.committedSimulationEvents.retainedStartEventIndex);
                    replay.replayEventRunIndexHint = 0U;
                    if (!restoreDepartureLedgerIfReached()) {
                        break;
                    }
                    continue;
                }
                CommittedSimulationEvent event{};
                if (!readCommittedSimulationEventAt(
                        persistence.committedSimulationEvents,
                        replay.replayEventCursor,
                        event,
                        &replay.replayEventRunIndexHint
                    )) {
                    ++replay.replayEventCursor;
                    continue;
                }
                if (!event.isRadiativeCoolingEvent &&
                    replay.executedPhysicsEventsOnCommandBuffer >= maximumPhysicsEventsThisFrame) {
                    break;
                }
                const auto eventStartClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
                    event.startElapsedClock, event.startElapsedSeconds
                );
                if (event.isRadiativeCoolingEvent) {
                    dispatchSurfaceRadiativeCoolingPassWithClock(
                        commandBuffer,
                        resources,
                        worldState,
                        replay.replayAnchor,
                        eventStartClock,
                        event.deltaSeconds
                    );
                } else {
                    if (replay.lastDispatchedSteadyClockNanoseconds == 0ULL) {
                        replay.lastDispatchedSteadyClockNanoseconds = currentSteadyClockNanoseconds();
                    }
                    dispatchSurfaceStep(
                        commandBuffer,
                        resources,
                        worldState,
                        replay.replayAnchor,
                        eventStartClock,
                        event.deltaSeconds
                    );
                }
                if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
                    break;
                }
                if (!event.isRadiativeCoolingEvent) {
                    ++replay.executedPhysicsEventsOnCommandBuffer;
                }
                ++replay.replayEventCursor;
                ++replay.executedReplayEventsOnCommandBuffer;
                recordedReplayGpuWork = true;
                if (!restoreDepartureLedgerIfReached()) {
                    break;
                }
                continue;
            }

            break;
        }
    }

    resources.protectedPreRecordSurfaceBufferIndex = previousProtectedSurfaceIndex;
    resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = previousProtectedLedgerIndex;
    resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex = previousProtectedInteriorIndex;
    replay.lastRecordedReplayEventCount = replay.executedReplayEventsOnCommandBuffer;
    replay.lastRecordedReplayPhysicsEventCount = replay.executedPhysicsEventsOnCommandBuffer;
    replay.lastDispatchedPhysicsEventCount = replay.executedPhysicsEventsOnCommandBuffer;

    if ((recordedReplayGpuWork || resources.failedSurfaceWriteCommandBuffer == commandBuffer) &&
        !replay.pendingSubmissionSnapshot.isValid) {
        replay.pendingSubmissionSnapshot = preRecordSnapshot;
    }

    const bool allEventsReplayed = replay.replayEventCursor >= totalEvents;
    const bool allDueShiftsReplayed =
        replay.shiftHistoryCursor >= replay.replayShifts.size() ||
        replay.replayShifts[replay.shiftHistoryCursor].eventIndex > totalEvents;
    const bool allDueModificationsReplayed =
        replay.modificationHistoryCursor >= replay.replayModifications.size() ||
        replay.replayModifications[replay.modificationHistoryCursor].appliedEventIndex > totalEvents;

    if (allEventsReplayed && allDueShiftsReplayed && allDueModificationsReplayed && !replay.hasDepartureBoundaryLedger) {
        // Never publish a CPU height estimate on an open command buffer (#112): keep OrbitalGlobe active
        // until the final replay command buffer is submitted and the authoritative GPU SurfaceProbe completes.
        replay.awaitingArrivalProbe = true;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    } else {
        replay.awaitingArrivalProbe = false;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = computeReplayProgressFraction(persistence);
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    }
}

void queueOrCompleteSurfaceReplay(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& initialReplayAnchor,
    std::uint64_t replayStartEvent,
    std::uint64_t executedStepCount,
    std::vector<RecordedSurfaceShift> shiftsToReplay,
    bool restoreDepartureBoundaryLedger,
    std::vector<engine::voxel::SurfaceLocalModification> modificationsToReplay,
    std::size_t replayBaseShiftCount
) {
    const bool applyDepartureLedger =
        restoreDepartureBoundaryLedger && persistence.activeRegionHistory.hasDepartureBoundaryLedger;
    const std::uint64_t remainingEvents =
        (executedStepCount > replayStartEvent) ? (executedStepCount - replayStartEvent) : 0ULL;
    const std::uint64_t totalWorkItems =
        remainingEvents + static_cast<std::uint64_t>(shiftsToReplay.size()) +
        static_cast<std::uint64_t>(modificationsToReplay.size());
    if (totalWorkItems == 0ULL) {
        const bool isDepartureLedgerRestored =
            !applyDepartureLedger ||
            uploadSurfaceBoundaryLedgerBlocking(resources, persistence.activeRegionHistory.departureBoundaryLedger);
        if (!isDepartureLedgerRestored) {
            persistence.replayState = PendingSurfaceReplayState{};
            persistence.replayState.isActive = true;
            persistence.replayState.replayEventCursor = executedStepCount;
            persistence.replayState.replayStartEventIndex = executedStepCount;
            persistence.replayState.replayBaseShiftCount = replayBaseShiftCount;
            persistence.replayState.replayAnchor = initialReplayAnchor;
            persistence.replayState.hasDepartureBoundaryLedger = true;
            persistence.replayState.departureLedgerEventIndex = executedStepCount;
            persistence.replayState.departureLedgerShiftCount = 0U;
            persistence.replayState.departureBoundaryLedger =
                persistence.activeRegionHistory.departureBoundaryLedger;
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
            return;
        }
        const bool compositedMissingSites =
            compositeMissingPersistentSitesBeforeArrivalProbe(resources, persistence, worldState);
        if (compositedMissingSites && publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
            worldState.pendingSurfaceTransition.isReplayInProgress = false;
            worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
            engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        } else {
            persistence.replayState = PendingSurfaceReplayState{};
            persistence.replayState.isActive = true;
            persistence.replayState.awaitingArrivalProbe = true;
            persistence.replayState.replayEventCursor = executedStepCount;
            persistence.replayState.replayStartEventIndex = executedStepCount;
            persistence.replayState.replayBaseShiftCount = replayBaseShiftCount;
            persistence.replayState.replayAnchor = initialReplayAnchor;
            worldState.pendingSurfaceTransition.isReplayInProgress = true;
            worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
            worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        }
        return;
    }

    persistence.replayState = PendingSurfaceReplayState{};
    persistence.replayState.isActive = true;
    persistence.replayState.replayEventCursor = replayStartEvent;
    persistence.replayState.replayStartEventIndex = replayStartEvent;
    persistence.replayState.replayBaseShiftCount = replayBaseShiftCount;
    persistence.replayState.replayAnchor = initialReplayAnchor;
    persistence.replayState.replayShifts = std::move(shiftsToReplay);
    persistence.replayState.replayModifications = std::move(modificationsToReplay);
    persistence.replayState.modificationHistoryCursor = 0U;
    persistence.replayState.hasDepartureBoundaryLedger = applyDepartureLedger;
    persistence.replayState.departureLedgerEventIndex =
        applyDepartureLedger ? persistence.activeRegionHistory.departureLedgerEventIndex : 0ULL;
    persistence.replayState.departureLedgerShiftCount =
        applyDepartureLedger ? persistence.activeRegionHistory.departureLedgerShiftCount : 0U;
    persistence.replayState.departureBoundaryLedger =
        applyDepartureLedger
            ? persistence.activeRegionHistory.departureBoundaryLedger
            : std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>{};
    worldState.pendingSurfaceTransition.isReplayInProgress = true;
    worldState.pendingSurfaceTransition.replayProgressFraction = 0.0;
    worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;

    bool fitsSingleFrameFastPath =
        totalWorkItems <= static_cast<std::uint64_t>(persistence.replayStepBudgetPerFrame);
    if (fitsSingleFrameFastPath && worldState.isSimulationPaused) {
        const std::uint32_t maximumFastPathPhysicsEvents =
            computeMaximumPhysicsEventsForPausedFrame(persistence, persistence.replayStepBudgetPerFrame);
        const std::uint64_t remainingPhysicsEvents = countPhysicsEventsInCommittedLedgerRange(
            persistence.committedSimulationEvents,
            replayStartEvent,
            executedStepCount,
            static_cast<std::uint64_t>(maximumFastPathPhysicsEvents) + 1ULL
        );
        if (remainingPhysicsEvents > static_cast<std::uint64_t>(maximumFastPathPhysicsEvents)) {
            fitsSingleFrameFastPath = false;
        }
    }

    if (fitsSingleFrameFastPath) {
        SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
        if (replayCommandBuffer == nullptr) {
            return;
        }
        advanceReplayBudgetOnCommandBuffer(
            replayCommandBuffer,
            resources,
            persistence,
            worldState,
            persistence.replayStepBudgetPerFrame,
            worldState.isSimulationPaused
        );
        if (resources.failedSurfaceWriteCommandBuffer == replayCommandBuffer) {
            SDL_CancelGPUCommandBuffer(replayCommandBuffer);
            resources.failedSurfaceWriteCommandBuffer = nullptr;
            rollbackPendingReplaySubmission(resources, persistence, &worldState);
            return;
        }
        SDL_GPUFence* submissionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(replayCommandBuffer);
        if (submissionFence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &submissionFence, 1U);
            SDL_ReleaseGPUFence(resources.gpuDevice, submissionFence);
            const std::uint32_t dispatchedPhysicsEvents = persistence.replayState.lastDispatchedPhysicsEventCount;
            const std::uint64_t dispatchStartNanoseconds = persistence.replayState.lastDispatchedSteadyClockNanoseconds;
            persistence.replayState.lastDispatchedPhysicsEventCount = 0U;
            persistence.replayState.lastDispatchedSteadyClockNanoseconds = 0ULL;
            if (dispatchedPhysicsEvents > 0U && dispatchStartNanoseconds > 0ULL) {
                const std::uint64_t completionNanoseconds = currentSteadyClockNanoseconds();
                if (completionNanoseconds > dispatchStartNanoseconds) {
                    const double elapsedMilliseconds =
                        static_cast<double>(completionNanoseconds - dispatchStartNanoseconds) * 1.0e-6;
                    recordCompletedReplayFrameDuration(persistence, dispatchedPhysicsEvents, elapsedMilliseconds);
                }
            }
            commitPendingReplaySubmission(persistence);
            completePendingArrivalProbeIfReady(resources, persistence, worldState);
        } else {
            rollbackPendingReplaySubmission(resources, persistence, &worldState);
        }
    }
}

} // namespace derivean::render::simulation
