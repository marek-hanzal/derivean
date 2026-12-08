#include "frame/fn/RecordGpuSimulationFrame.hpp"
#include "frame/fn/RewindGpuSimulationFrame.hpp"
#include "frame/fn/ApplyGpuReset.hpp"
#include "thermal/fn/DispatchRadiativeTimeJump.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "planet/fn/DispatchPlanetContinuum.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "readback/fn/RecordGpuSimulationReadbacks.hpp"
#include "surface/fn/SurfaceLiveShift.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "surface/fn/DispatchSurfaceStep.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::render::simulation {

bool beginFrameSubmission(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return false;
    }
    capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState);
    return applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, persistence, worldState);
}

bool dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool requestPlanetDiagnosticsReadback
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return false;
    }

    capturePendingFrameSubmissionSnapshot(commandBuffer, resources, persistence, worldState, stepDeltaSeconds);
    if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
        return false;
    }
    if (!applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources, persistence, worldState)) {
        rewindPreAppliedLiveStep(resources, worldState, stepDeltaSeconds);
        return false;
    }

    const bool activeSurfaceStale = (worldState.orbitalMacroEpoch != persistence.activeSurfaceBufferMacroEpoch);
    if (activeSurfaceStale) {
        // Discard any pre-warp walking shift targeting a superseded surface buffer; returning to SurfaceVoxels
        // rebuilds the entire 4-domain surface directly from the evolved authoritative GPU planet (#87).
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
    } else if (!persistence.replayState.isActive &&
               (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
                std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6)) {
        recordPendingLiveSurfaceShift(commandBuffer, resources, persistence, worldState);
        if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
            return false;
        }
    }

    // When a live GPU surface shift fails and remains pending, active GPU surface cells still belong to
    // persistence.activeRegionHistory.currentAnchor rather than the newly advanced worldState.surfaceAnchor.
    // Keep local physics on that committed anchor and suppress SurfaceProbe dispatch/readback until retry
    // succeeds so old GPU cells are never stamped with the new anchor generation (#111 P2).
    const bool hasUnsyncedLiveSurfaceShift =
        !activeSurfaceStale &&
        !persistence.replayState.isActive &&
        (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
         std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6);
    const engine::voxel::SurfaceAnchor& committedSurfaceAnchor =
        hasUnsyncedLiveSurfaceShift ? persistence.activeRegionHistory.currentAnchor : worldState.surfaceAnchor;

    auto& frameSnapshot = persistence.pendingFrameSubmissionSnapshot;
    if (!activeSurfaceStale && completePendingArrivalProbeIfReady(resources, persistence, worldState) &&
        frameSnapshot.isValid && frameSnapshot.commandBuffer == commandBuffer) {
        // The arrival probe commits independently of the open frame. Keep the landing and its
        // warp cancellation together if the open frame rolls back.
        frameSnapshot.worldPendingSurfaceTransition = worldState.pendingSurfaceTransition;
        frameSnapshot.worldActiveViewMode = worldState.activeViewMode;
        frameSnapshot.worldPendingOrbitalWarpSeconds = worldState.pendingOrbitalWarpSeconds;
        frameSnapshot.worldPendingContinuousOrbitalWarpSeconds = worldState.pendingContinuousOrbitalWarpSeconds;
        frameSnapshot.worldIsPendingOrbitalWarpGeological = worldState.isPendingOrbitalWarpGeological;
    }

    bool forcePlanetDiagnosticsReadback = requestPlanetDiagnosticsReadback;
    if (worldState.pendingRadiativeTimeJumpSeconds > 0.0) {
        // A queued jump precedes the live tick the caller already advanced.
        rewindPreAppliedLiveStep(resources, worldState, stepDeltaSeconds);
        const double jumpSeconds = std::exchange(worldState.pendingRadiativeTimeJumpSeconds, 0.0);
        worldState.pendingRadiativeTimeJumpSeconds =
            dispatchRadiativeTimeJumpOnResources(commandBuffer, resources, persistence, worldState, jumpSeconds);
        resources.deferredPlanetReadbackRequested = true;
        if (resources.failedSurfaceWriteCommandBuffer == commandBuffer ||
            worldState.pendingRadiativeTimeJumpSeconds > 0.0) {
            return false;
        }
        if (stepDeltaSeconds > 0.0) {
            engine::world::advanceWorldSimulationClock(worldState, stepDeltaSeconds);
            ++worldState.completedSimulationSteps;
        }
        forcePlanetDiagnosticsReadback = true;
    }

    const bool hasUninitializedSurfaceReset =
        worldState.requiresGpuSurfaceReset &&
        resources.surfaceResetDomainsInitializedAnchorGeneration != worldState.surfaceAnchorGeneration;
    const bool activeSurfaceReady = !activeSurfaceStale && !hasUninitializedSurfaceReset;

    if (stepDeltaSeconds > 0.0) {
        const auto currentWorldClock = engine::world::resolveWorldSimulationClock(worldState);
        const auto stepStartClock = derivean::simulation::time::clampNonNegativeSimulationClock(
            derivean::simulation::time::advanceSimulationClock(currentWorldClock, -stepDeltaSeconds)
        );
        if (!dispatchPlanetContinuumStep(commandBuffer, resources, worldState, stepStartClock, stepDeltaSeconds)) {
            // Callers pre-advance the live clock. Reject just this step before recording surface work or replay.
            rewindPreAppliedLiveStep(resources, worldState, stepDeltaSeconds);
            resources.deferredPlanetReadbackRequested =
                resources.deferredPlanetReadbackRequested || forcePlanetDiagnosticsReadback;
            return false;
        }
        const double stepStartSeconds = derivean::simulation::time::toTotalSeconds(stepStartClock);
        const CommittedSimulationEvent committedStepEvent = appendCommittedSimulationEvent(
            persistence.committedSimulationEvents,
            CommittedSimulationEvent{stepStartSeconds, stepDeltaSeconds, false, stepStartClock}
        );
        if (activeSurfaceReady && !persistence.replayState.isActive) {
            dispatchSurfaceStep(
                commandBuffer,
                resources,
                worldState,
                committedSurfaceAnchor,
                committedStepEvent.startElapsedClock,
                committedStepEvent.deltaSeconds
            );
            if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
                return false;
            }
        }
    }

    if (!activeSurfaceStale && persistence.replayState.isActive) {
        const bool isPausedReplayFrame = worldState.isSimulationPaused && (stepDeltaSeconds <= 0.0);
        advanceReplayBudgetOnCommandBuffer(
            commandBuffer,
            resources,
            persistence,
            worldState,
            persistence.replayStepBudgetPerFrame,
            isPausedReplayFrame
        );
        if (resources.failedSurfaceWriteCommandBuffer == commandBuffer) {
            return false;
        }
    }
    recordGpuSimulationReadbacks(
        commandBuffer, resources, persistence, worldState, cameraRayOriginMeters, cameraRayDirectionUnit,
        activeSurfaceReady, hasUnsyncedLiveSurfaceShift, forcePlanetDiagnosticsReadback
    );
    return true;
}

} // namespace derivean::render::simulation
