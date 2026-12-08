// Cohesive rollback contract capturing and restoring the same recorded-frame host state, clocks and protected GPU slots (284 lines).
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "surface/fn/BackupSurfacePersistenceForPlanetReset.hpp"
#include "chronology/fn/CanonicalOrbitalWarpQuantum.hpp"
#include "time/type/SimulationClock.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

namespace {

derivean::simulation::time::SimulationClock resolveClockBeforePreAppliedLiveStep(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& worldClock,
    double stepDeltaSeconds
) noexcept {
    const auto reconstructedClock = derivean::simulation::time::clampNonNegativeSimulationClock(
        derivean::simulation::time::advanceSimulationClock(worldClock, -stepDeltaSeconds)
    );
    const auto previousStepCount =
        (worldState.completedSimulationSteps > 0ULL) ? (worldState.completedSimulationSteps - 1ULL) : 0ULL;
    if (resources.gpuPlanetCommittedStepCount != previousStepCount) {
        return reconstructedClock;
    }
    const auto gpuClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
    );
    const double toleranceSeconds = derivean::simulation::astronomy::computeEpochTransitionToleranceSeconds(
        reconstructedClock, derivean::simulation::time::toTotalSeconds(reconstructedClock)
    );
    return std::abs(derivean::simulation::time::computeSimulationClockDifferenceSeconds(
        gpuClock, reconstructedClock
    )) <= toleranceSeconds ? gpuClock : reconstructedClock;
}

} // namespace

void capturePendingFrameSubmissionSnapshot(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double preAppliedStepDeltaSeconds
) noexcept {
    if (commandBuffer == nullptr) {
        return;
    }
    auto& snapshot = persistence.pendingFrameSubmissionSnapshot;
    const bool staleResetSnapshotOnReusedPointer =
        snapshot.isValid &&
        snapshot.commandBuffer == commandBuffer &&
        snapshot.recordedPlanetReset &&
        resources.activeRecordingCommandBuffer != commandBuffer;
    if (snapshot.isValid && snapshot.commandBuffer == commandBuffer && !staleResetSnapshotOnReusedPointer) {
        return;
    }
    if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
        resources.failedSurfaceWriteCommandBuffer = nullptr;
    }
    // Both readbacks retain their last recorded copy until this command buffer submits or cancels.
    resources.lastDispatchedIncludedProbe = false;
    resources.recordedPlanetReadback.reset();
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        persistence.pendingPlanetResetPersistenceBackup = PlanetResetPersistenceBackup{};
    }

    const auto resolvedWorldClock = engine::world::resolveWorldSimulationClock(worldState);
    const auto resolvedGpuCommittedClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds
    );
    const auto resolvedWorldSynchronizedPlanetClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        worldState.lastSynchronizedPlanetClock, worldState.lastSyncedPlanetTimeSeconds
    );

    derivean::simulation::time::SimulationClock preRecordElapsedSimulationClock = resolvedWorldClock;
    std::uint64_t preRecordCompletedSimulationSteps = worldState.completedSimulationSteps;
    if (preAppliedStepDeltaSeconds > 0.0) {
        preRecordElapsedSimulationClock =
            resolveClockBeforePreAppliedLiveStep(resources, worldState, resolvedWorldClock, preAppliedStepDeltaSeconds);
        if (preRecordCompletedSimulationSteps > 0ULL) {
            --preRecordCompletedSimulationSteps;
        }
    }

    snapshot.isValid = true;
    snapshot.commandBuffer = commandBuffer;
    snapshot.worldState = &worldState;
    snapshot.worldElapsedSimulationClock = preRecordElapsedSimulationClock;
    snapshot.worldElapsedSimulationSeconds =
        derivean::simulation::time::toTotalSeconds(preRecordElapsedSimulationClock);
    snapshot.worldCompletedSimulationSteps = preRecordCompletedSimulationSteps;
    snapshot.worldMicroStepAccumulatorSeconds = worldState.microStepAccumulatorSeconds;
    snapshot.worldPendingSingleStepCount = worldState.pendingSingleStepCount;
    snapshot.worldPendingOrbitalWarpSeconds = worldState.pendingOrbitalWarpSeconds;
    snapshot.worldPendingContinuousOrbitalWarpSeconds = worldState.pendingContinuousOrbitalWarpSeconds;
    snapshot.worldIsPendingOrbitalWarpGeological = worldState.isPendingOrbitalWarpGeological;
    snapshot.worldOrbitalMacroEpoch = worldState.orbitalMacroEpoch;
    snapshot.worldPendingRadiativeTimeJumpSeconds = worldState.pendingRadiativeTimeJumpSeconds;
    snapshot.worldPendingGpuShiftEastMeters = worldState.pendingGpuShiftEastMeters;
    snapshot.worldPendingGpuShiftNorthMeters = worldState.pendingGpuShiftNorthMeters;
    snapshot.worldPendingSurfaceTransition = worldState.pendingSurfaceTransition;
    snapshot.worldActiveViewMode = worldState.activeViewMode;
    snapshot.worldRequiresGpuPlanetReset = worldState.requiresGpuPlanetReset;
    snapshot.worldRequiresGpuSurfaceReset = worldState.requiresGpuSurfaceReset;
    snapshot.worldLastSynchronizedPlanetClock = resolvedWorldSynchronizedPlanetClock;
    snapshot.worldLastSynchronizedPlanetTimeSeconds =
        derivean::simulation::time::toTotalSeconds(resolvedWorldSynchronizedPlanetClock);
    snapshot.worldActiveSurfaceBufferMacroEpoch = worldState.activeSurfaceBufferMacroEpoch;
    snapshot.worldPlayerVerticalVelocityMetersPerSecond = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
    snapshot.worldPlayerIsGrounded = worldState.playerLocomotion.isGrounded;
    snapshot.recordedPlanetReset = false;
    snapshot.recordedSurfaceResetInitialization = false;
    snapshot.planetResetPublishedGeneration = 0ULL;
    snapshot.committedSimulationEventCount =
        computeCommittedSimulationEventCount(persistence.committedSimulationEvents);
    snapshot.hasCommittedEventTailRecordedClock = !persistence.committedSimulationEvents.eventRuns.empty();
    snapshot.committedEventTailRecordedClock = snapshot.hasCommittedEventTailRecordedClock
        ? persistence.committedSimulationEvents.eventRuns.back().latestRecordedStartClock
        : derivean::simulation::time::SimulationClock{};
    snapshot.activePlanetBufferIndex = resources.activePlanetBufferIndex;
    snapshot.gpuPlanetCommittedClock = resolvedGpuCommittedClock;
    snapshot.gpuPlanetCommittedElapsedSeconds =
        derivean::simulation::time::toTotalSeconds(resolvedGpuCommittedClock);
    snapshot.gpuPlanetCommittedStepCount = resources.gpuPlanetCommittedStepCount;
    snapshot.planetContinuumStepDurationSeconds = resources.planetContinuumStepDurationSeconds;
    snapshot.deferredPlanetReadbackRequested = resources.deferredPlanetReadbackRequested;
    snapshot.publishedPlanetReadbackGeneration = resources.publishedPlanetReadbackGeneration;
    snapshot.nextPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration;
    snapshot.surfaceResetDomainsInitializedAnchorGeneration = resources.surfaceResetDomainsInitializedAnchorGeneration;
    snapshot.activeSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
    snapshot.activeDomainBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
    snapshot.activeSurfaceAnchorInteriorBufferIndex = resources.activeSurfaceAnchorInteriorBufferIndex;
    resources.protectedPreRecordSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
    resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
    resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex = resources.activeSurfaceAnchorInteriorBufferIndex;
    snapshot.domainShiftRemainderEastMeters = resources.domainShiftRemainderEastMeters;
    snapshot.domainShiftRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
    snapshot.nextProbeBufferIndex = resources.nextProbeBufferIndex;
    snapshot.deferReplayWorkThisFrame = persistence.replayState.deferReplayWorkThisFrame;
    snapshot.activeRegionAppliedShiftCount = persistence.activeRegionHistory.appliedShifts.size();
    snapshot.activeRegionCurrentAnchor = persistence.activeRegionHistory.currentAnchor;
    snapshot.persistentSiteMaterializationStates.clear();
    snapshot.persistentSiteMaterializedModificationCounts.clear();
    snapshot.persistentSitePendingOrbitalWarpEventCounts.clear();
    snapshot.persistentSiteMaterializationStates.reserve(persistence.persistentModifiedSites.size());
    snapshot.persistentSiteMaterializedModificationCounts.reserve(persistence.persistentModifiedSites.size());
    snapshot.persistentSitePendingOrbitalWarpEventCounts.reserve(persistence.persistentModifiedSites.size());
    for (const auto& site : persistence.persistentModifiedSites) {
        snapshot.persistentSiteMaterializationStates.push_back(site.domainMaterializationState);
        snapshot.persistentSiteMaterializedModificationCounts.push_back(site.materializedModificationCountPerDomain);
        snapshot.persistentSitePendingOrbitalWarpEventCounts.push_back(
            computeCommittedSimulationEventCount(site.pendingOrbitalWarpEvents)
        );
    }
}

void rollbackPendingFrameSubmission(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState* worldState
) noexcept {
    const FrameSubmissionRollbackSnapshot snapshot = persistence.pendingFrameSubmissionSnapshot;
    if (!snapshot.isValid) {
        return;
    }
    engine::world::SimulationWorldState* targetWorldState =
        (worldState != nullptr) ? worldState : snapshot.worldState;
    if (targetWorldState != nullptr) {
        engine::world::setWorldSimulationClock(*targetWorldState, snapshot.worldElapsedSimulationClock);
        targetWorldState->completedSimulationSteps = snapshot.worldCompletedSimulationSteps;
        targetWorldState->microStepAccumulatorSeconds = snapshot.worldMicroStepAccumulatorSeconds;
        targetWorldState->pendingSingleStepCount = snapshot.worldPendingSingleStepCount;
        targetWorldState->pendingOrbitalWarpSeconds = snapshot.worldPendingOrbitalWarpSeconds;
        targetWorldState->pendingContinuousOrbitalWarpSeconds = snapshot.worldPendingContinuousOrbitalWarpSeconds;
        targetWorldState->isPendingOrbitalWarpGeological = snapshot.worldIsPendingOrbitalWarpGeological;
        targetWorldState->orbitalMacroEpoch = snapshot.worldOrbitalMacroEpoch;
        targetWorldState->pendingRadiativeTimeJumpSeconds = snapshot.worldPendingRadiativeTimeJumpSeconds;
        targetWorldState->pendingGpuShiftEastMeters = snapshot.worldPendingGpuShiftEastMeters;
        targetWorldState->pendingGpuShiftNorthMeters = snapshot.worldPendingGpuShiftNorthMeters;
        targetWorldState->pendingSurfaceTransition = snapshot.worldPendingSurfaceTransition;
        targetWorldState->activeViewMode = snapshot.worldActiveViewMode;
        if (snapshot.recordedPlanetReset) {
            targetWorldState->requiresGpuPlanetReset = snapshot.worldRequiresGpuPlanetReset;
            targetWorldState->lastSynchronizedPlanetClock = snapshot.worldLastSynchronizedPlanetClock;
            targetWorldState->lastSyncedPlanetTimeSeconds = snapshot.worldLastSynchronizedPlanetTimeSeconds;
            targetWorldState->activeSurfaceBufferMacroEpoch = snapshot.worldActiveSurfaceBufferMacroEpoch;
        }
        if (snapshot.recordedPlanetReset || snapshot.recordedSurfaceResetInitialization) {
            targetWorldState->requiresGpuSurfaceReset = snapshot.worldRequiresGpuSurfaceReset;
            targetWorldState->playerLocomotion.verticalVelocityMetersPerSecond =
                snapshot.worldPlayerVerticalVelocityMetersPerSecond;
            targetWorldState->playerLocomotion.isGrounded = snapshot.worldPlayerIsGrounded;
        }
    }
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        restorePlanetResetPersistenceBackup(persistence, targetWorldState);
    } else {
        truncateCommittedSimulationEventLedger(
            persistence.committedSimulationEvents,
            snapshot.committedSimulationEventCount,
            snapshot.hasCommittedEventTailRecordedClock,
            snapshot.committedEventTailRecordedClock
        );
        if (persistence.activeRegionHistory.appliedShifts.size() > snapshot.activeRegionAppliedShiftCount) {
            persistence.activeRegionHistory.appliedShifts.resize(snapshot.activeRegionAppliedShiftCount);
        }
        persistence.activeRegionHistory.currentAnchor = snapshot.activeRegionCurrentAnchor;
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
            if (siteIndex < snapshot.persistentSitePendingOrbitalWarpEventCounts.size()) {
                truncateCommittedSimulationEventLedger(
                    persistence.persistentModifiedSites[siteIndex].pendingOrbitalWarpEvents,
                    snapshot.persistentSitePendingOrbitalWarpEventCounts[siteIndex]
                );
            }
        }
    }
    resources.activePlanetBufferIndex = snapshot.activePlanetBufferIndex;
    resources.gpuPlanetCommittedClock = snapshot.gpuPlanetCommittedClock;
    resources.gpuPlanetCommittedElapsedSeconds = snapshot.gpuPlanetCommittedElapsedSeconds;
    resources.gpuPlanetCommittedStepCount = snapshot.gpuPlanetCommittedStepCount;
    resources.preRecordPlanetClock = snapshot.gpuPlanetCommittedClock;
    resources.preRecordPlanetElapsedSeconds = snapshot.gpuPlanetCommittedElapsedSeconds;
    resources.preRecordPlanetStepCount = snapshot.gpuPlanetCommittedStepCount;
    resources.planetContinuumStepDurationSeconds = snapshot.planetContinuumStepDurationSeconds;
    resources.preRecordPlanetContinuumStepDurationSeconds = snapshot.planetContinuumStepDurationSeconds;
    resources.deferredPlanetReadbackRequested = snapshot.deferredPlanetReadbackRequested;
    if (snapshot.recordedPlanetReset &&
        resources.publishedPlanetReadbackGeneration == snapshot.planetResetPublishedGeneration) {
        resources.publishedPlanetReadbackGeneration = snapshot.publishedPlanetReadbackGeneration;
    }
    resources.nextPlanetReadbackGeneration =
        std::max(snapshot.nextPlanetReadbackGeneration, resources.publishedPlanetReadbackGeneration + 1ULL);
    if (snapshot.recordedPlanetReset || snapshot.recordedSurfaceResetInitialization) {
        resources.surfaceResetDomainsInitializedAnchorGeneration =
            snapshot.surfaceResetDomainsInitializedAnchorGeneration;
    }
    resources.activeSurfaceBufferIndex = snapshot.activeSurfaceBufferIndex;
    resources.activeDomainBoundaryLedgerBufferIndex = snapshot.activeDomainBoundaryLedgerBufferIndex;
    resources.activeSurfaceAnchorInteriorBufferIndex = snapshot.activeSurfaceAnchorInteriorBufferIndex;
    resources.domainShiftRemainderEastMeters = snapshot.domainShiftRemainderEastMeters;
    resources.domainShiftRemainderNorthMeters = snapshot.domainShiftRemainderNorthMeters;
    resources.nextProbeBufferIndex = snapshot.nextProbeBufferIndex;
    persistence.replayState.deferReplayWorkThisFrame = snapshot.deferReplayWorkThisFrame;
    persistence.pendingFrameSubmissionSnapshot = FrameSubmissionRollbackSnapshot{};
    if (persistence.pendingPlanetResetPersistenceBackup.isValid) {
        persistence.pendingPlanetResetPersistenceBackup = PlanetResetPersistenceBackup{};
    }
}

void rewindPreAppliedLiveStep(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds
) noexcept {
    if (stepDeltaSeconds <= 0.0) {
        return;
    }
    const auto clock = engine::world::resolveWorldSimulationClock(worldState);
    engine::world::setWorldSimulationClock(
        worldState,
        resolveClockBeforePreAppliedLiveStep(resources, worldState, clock, stepDeltaSeconds)
    );
    if (worldState.completedSimulationSteps > 0ULL) {
        --worldState.completedSimulationSteps;
    }
}

} // namespace derivean::render::simulation
