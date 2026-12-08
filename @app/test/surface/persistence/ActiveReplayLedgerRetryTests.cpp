// One active Path B replay tracks its checkpoint, cursors, and balances through a failed upload and retry (443 lines).
#include "surface/persistence/DepartureLedgerScenarios.hpp"

#include "surface/persistence/DepartureLedgerFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "planet/fn/DispatchPlanetContinuum.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "surface/fn/DispatchSurfaceStep.hpp"
#include "surface/fn/DispatchSurfaceShift.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "replay/fn/ResolvePlanetSnapshotEpoch.hpp"
#include "replay/fn/RecordSurfaceRegionShift.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <initializer_list>
#include <vector>

namespace derivean::application::test::surface::persistence {

// Branch 1 (#107 P2 active replay): seed 42, 1 live simulation step, pause, 240 frames @ 25 km/s flight,
// LRU eviction, Path B return, missing ledgerUploadStagingBuffer on checkpoint restore upload ->
// preserve checkpoint & cursors, defer landing completion, retry after buffer restoration -> bit-exact cells & D0..D3 ledger.
bool verifyActiveReplayLedgerRetry(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState activeReplayWorld = engine::world::createInitialSimulationWorld(42ULL);
    activeReplayWorld.isSimulationPaused = false;
    engine::world::switchActiveViewMode(activeReplayWorld, engine::camera::ViewMode::SurfaceVoxels);
    activeReplayWorld.cameraState.isWalkModeEnabled = false;
    activeReplayWorld.cameraState.surfacePositionMeters.y = 5000.0f;

    render::simulation::GpuSimulationResources activeReplayResources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, activeReplayWorld, activeReplayResources)) {
        return false;
    }
    activeReplayResources.activeRecordingCommandBuffer = nullptr;
    activeReplayResources.preRecordPlanetElapsedSeconds = activeReplayWorld.elapsedSimulationSeconds;
    activeReplayResources.preRecordPlanetStepCount = activeReplayWorld.completedSimulationSteps;
    activeReplayResources.gpuPlanetCommittedElapsedSeconds = activeReplayWorld.elapsedSimulationSeconds;
    activeReplayResources.gpuPlanetCommittedStepCount = activeReplayWorld.completedSimulationSteps;
    if (!render::simulation::publishAuthoritativeGpuOriginFootProbe(activeReplayResources, activeReplayWorld, false)) {
        render::simulation::releaseGpuSimulationResources(activeReplayResources);
        return false;
    }

    render::simulation::SurfaceRegionPersistenceState activeReplayPersistence{};
    render::simulation::resetSurfaceRegionPersistence(activeReplayPersistence, activeReplayWorld, true);

    // Execute 1 production Metal live simulation step (1/60 s) before pausing.
    {
        const double consumedStepDeltaSeconds =
            engine::world::consumeFrameSimulationDeltaSeconds(activeReplayWorld, 1.0 / 60.0);
        const double stepStartElapsedSeconds =
            std::max(0.0, activeReplayWorld.elapsedSimulationSeconds - consumedStepDeltaSeconds);
        render::simulation::appendCommittedSimulationEvent(
            activeReplayPersistence.committedSimulationEvents,
            render::simulation::CommittedSimulationEvent{stepStartElapsedSeconds, consumedStepDeltaSeconds, false}
        );
        SDL_GPUCommandBuffer* stepCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::dispatchPlanetContinuumStep(
            stepCommandBuffer,
            activeReplayResources,
            activeReplayWorld,
            stepStartElapsedSeconds,
            consumedStepDeltaSeconds
        );
        render::simulation::dispatchSurfacePhysicsSubsteps(
            stepCommandBuffer,
            activeReplayResources,
            activeReplayWorld,
            activeReplayWorld.surfaceAnchor,
            stepStartElapsedSeconds,
            consumedStepDeltaSeconds
        );
        render::simulation::dispatchSurfaceRadiativeCoolingPassWithClock(
            stepCommandBuffer,
            activeReplayResources,
            activeReplayWorld,
            activeReplayWorld.surfaceAnchor,
            derivean::simulation::time::makeSimulationClock(stepStartElapsedSeconds),
            consumedStepDeltaSeconds
        );
        submitCommandBufferAndWait(graphicsDevice, stepCommandBuffer);
        activeReplayResources.activeRecordingCommandBuffer = nullptr;
    }
    if (activeReplayWorld.completedSimulationSteps != 1ULL) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 P2 active replay): expected 1 live step.\n");
        render::simulation::releaseGpuSimulationResources(activeReplayResources);
        return false;
    }
    activeReplayWorld.isSimulationPaused = true;

    // Fly straight East at 25 km/s @ 60 Hz for 240 frames using the exact production shift path.
    const float stepMetersPerFrame = 25000.0f / 60.0f;
    for (int frameIndex = 0; frameIndex < 240; ++frameIndex) {
        engine::world::moveSurfaceCameraAndReanchor(activeReplayWorld, stepMetersPerFrame, 0.0f, 0.0f);
        const double shiftEastMeters = activeReplayWorld.pendingGpuShiftEastMeters;
        const double shiftNorthMeters = activeReplayWorld.pendingGpuShiftNorthMeters;
        activeReplayWorld.pendingGpuShiftEastMeters = 0.0;
        activeReplayWorld.pendingGpuShiftNorthMeters = 0.0;

        SDL_GPUCommandBuffer* shiftCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        const double domain3SpacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[3]);
        const bool willShiftDomain3 =
            (std::abs(activeReplayResources.domainShiftRemainderEastMeters[3] + shiftEastMeters) >= 0.5 * domain3SpacingMeters) ||
            (std::abs(activeReplayResources.domainShiftRemainderNorthMeters[3] + shiftNorthMeters) >= 0.5 * domain3SpacingMeters);
        const bool isPlanetSyncStale =
            std::abs(activeReplayResources.gpuPlanetCommittedElapsedSeconds - activeReplayWorld.lastSyncedPlanetTimeSeconds) > 1.0e-9 ||
            activeReplayWorld.currentPlanetState.completedStepCount != activeReplayResources.gpuPlanetCommittedStepCount;
        if (willShiftDomain3 && isPlanetSyncStale) {
            render::simulation::syncCurrentPlanetStateBlocking(
                activeReplayResources, activeReplayWorld, shiftCommandBuffer
            );
        }

        const std::uint64_t shiftSnapshotEpoch =
            render::simulation::resolveCurrentPlanetSnapshotEpoch(activeReplayPersistence, activeReplayWorld);
        const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            activeReplayWorld.planetGrid,
            activeReplayWorld.planetConfiguration,
            activeReplayWorld.currentPlanetState,
            activeReplayWorld.surfaceAnchor.anchorDirection
        );
        const engine::gpu::SurfacePlanetSpatialPatch shiftSpatialPatch =
            engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
                activeReplayWorld.planetGrid,
                activeReplayWorld.planetConfiguration,
                activeReplayWorld.currentPlanetState,
                activeReplayWorld.surfaceAnchor,
                shiftSnapshotEpoch,
                activeReplayPersistence.recordedPlanetCellSnapshots
            );
        const glm::vec4 fallbackState{
            0.0f,
            static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
            static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
                derivean::simulation::material::resolveThermodynamicMaterialIdentifier(
                    activeReplayWorld.currentPlanetState.primaryFluidMaterial
                )
            )),
            static_cast<float>(anchorSample.bedrockElevationMeters),
        };
        const render::simulation::SurfaceAnchorInteriorColumn hostInteriorColumn =
            render::simulation::sampleAuthoritativeHostInteriorColumn(
                activeReplayWorld, activeReplayWorld.surfaceAnchor
            );
        render::simulation::uploadSurfaceAnchorInteriorWithinCommandBuffer(
            shiftCommandBuffer, activeReplayResources, hostInteriorColumn
        );
        const engine::gpu::GpuCrustReliefParams shiftCrustRelief =
            engine::gpu::buildSurfaceCrustReliefParams(
                activeReplayWorld.planetConfiguration, activeReplayWorld.surfaceAnchor
            );
        render::simulation::dispatchSurfaceShift(
            shiftCommandBuffer,
            activeReplayResources,
            shiftEastMeters,
            shiftNorthMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            &shiftSpatialPatch,
            &shiftCrustRelief
        );
        render::simulation::recordActiveRegionShift(
            activeReplayPersistence,
            activeReplayWorld.surfaceAnchor,
            shiftEastMeters,
            shiftNorthMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            hostInteriorColumn,
            true,
            shiftSnapshotEpoch,
            activeReplayWorld.currentPlanetState.primaryFluidMaterial,
            shiftSpatialPatch.hasSpatialSamples,
            activeReplayResources.domainShiftRemainderEastMeters,
            activeReplayResources.domainShiftRemainderNorthMeters
        );
        SDL_SubmitGPUCommandBuffer(shiftCommandBuffer);
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

    const auto flownEndpointDirection = activeReplayWorld.surfaceAnchor.anchorDirection;
    std::vector<engine::gpu::GpuSurfaceCellState> expectedActiveSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> expectedActiveBoundaryLedger{};
    if (!render::simulation::downloadActiveSurfaceStates(activeReplayResources, expectedActiveSurfaceStates) ||
        !render::simulation::downloadSurfaceBoundaryLedger(activeReplayResources, expectedActiveBoundaryLedger)) {
        render::simulation::releaseGpuSimulationResources(activeReplayResources);
        return false;
    }

    // Evict flown site from the 4-slot RAM LRU cache via 5 distant landings.
    for (const auto& distantDirection : distantEvictionDirections) {
        engine::world::switchActiveViewMode(activeReplayWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(activeReplayWorld, distantDirection);
        render::simulation::preparePendingSurfaceTransition(
            activeReplayResources, activeReplayPersistence, activeReplayWorld
        );
    }

    // Return to evicted flown endpoint via Path B.
    engine::world::switchActiveViewMode(activeReplayWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(activeReplayWorld, flownEndpointDirection);
    render::simulation::preparePendingSurfaceTransition(
        activeReplayResources, activeReplayPersistence, activeReplayWorld
    );

    const std::uint64_t checkpointEventIndex = activeReplayPersistence.replayState.departureLedgerEventIndex;
    const std::size_t checkpointShiftCount = activeReplayPersistence.replayState.departureLedgerShiftCount;
    if (!activeReplayPersistence.replayState.isActive ||
        !activeReplayPersistence.replayState.hasDepartureBoundaryLedger ||
        checkpointEventIndex != 1ULL ||
        checkpointShiftCount == 0U) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 P2 active replay setup): active=%d hasLedger=%d checkpoint=(%llu,%zu)\n",
            activeReplayPersistence.replayState.isActive ? 1 : 0,
            activeReplayPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
            static_cast<unsigned long long>(checkpointEventIndex),
            checkpointShiftCount
        );
        render::simulation::releaseGpuSimulationResources(activeReplayResources);
        return false;
    }

    // Drain replay batches until the final batch that reaches the departure ledger checkpoint.
    int preCheckpointSafetyFrames = 0;
    while (activeReplayPersistence.replayState.shiftHistoryCursor + activeReplayPersistence.replayStepBudgetPerFrame <
               checkpointShiftCount &&
           preCheckpointSafetyFrames < 100) {
        SDL_GPUCommandBuffer* replayCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::advanceReplayBudgetOnCommandBuffer(
            replayCommandBuffer,
            activeReplayResources,
            activeReplayPersistence,
            activeReplayWorld,
            activeReplayPersistence.replayStepBudgetPerFrame
        );
        submitCommandBufferAndWait(graphicsDevice, replayCommandBuffer);
        render::simulation::commitPendingReplaySubmission(activeReplayPersistence);
        preCheckpointSafetyFrames += 1;
    }

    // Inject missing ledgerUploadStagingBuffer on the checkpoint-reaching upload (and verify a second failed retry too).
    SDL_GPUTransferBuffer* savedLedgerUploadStagingBuffer = activeReplayResources.ledgerUploadStagingBuffer;
    activeReplayResources.ledgerUploadStagingBuffer = nullptr;

    for (int failedAttemptIndex = 0; failedAttemptIndex < 2; ++failedAttemptIndex) {
        SDL_GPUCommandBuffer* failingReplayCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::advanceReplayBudgetOnCommandBuffer(
            failingReplayCommandBuffer,
            activeReplayResources,
            activeReplayPersistence,
            activeReplayWorld,
            activeReplayPersistence.replayStepBudgetPerFrame
        );
        submitCommandBufferAndWait(graphicsDevice, failingReplayCommandBuffer);
        render::simulation::commitPendingReplaySubmission(activeReplayPersistence);

        const bool completedDespiteFailure = render::simulation::completePendingArrivalProbeIfReady(
            activeReplayResources, activeReplayPersistence, activeReplayWorld
        );
        if (completedDespiteFailure ||
            !activeReplayPersistence.replayState.isActive ||
            activeReplayPersistence.replayState.awaitingArrivalProbe ||
            !activeReplayPersistence.replayState.hasDepartureBoundaryLedger ||
            activeReplayPersistence.replayState.replayEventCursor != checkpointEventIndex ||
            activeReplayPersistence.replayState.shiftHistoryCursor != checkpointShiftCount ||
            !activeReplayWorld.pendingSurfaceTransition.isReplayInProgress ||
            activeReplayWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            activeReplayResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 active replay fault attempt %d): completed=%d active=%d awaitingProbe=%d hasLedger=%d cursor=(%llu,%zu) expected=(%llu,%zu) view=%d\n",
                failedAttemptIndex,
                completedDespiteFailure ? 1 : 0,
                activeReplayPersistence.replayState.isActive ? 1 : 0,
                activeReplayPersistence.replayState.awaitingArrivalProbe ? 1 : 0,
                activeReplayPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
                static_cast<unsigned long long>(activeReplayPersistence.replayState.replayEventCursor),
                activeReplayPersistence.replayState.shiftHistoryCursor,
                static_cast<unsigned long long>(checkpointEventIndex),
                checkpointShiftCount,
                static_cast<int>(activeReplayWorld.activeViewMode)
            );
            render::simulation::releaseGpuSimulationResources(activeReplayResources);
            return false;
        }
    }

    // Restore staging buffer, record the checkpoint departure ledger upload, verify arrival cannot finalize
    // before GPU submission commits, then cancel that exact command buffer and verify rollback preserves
    // hasDepartureBoundaryLedger and cursors at (event=1, shift=92) (#107 P2).
    activeReplayResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
    {
        SDL_GPUCommandBuffer* cancelledUploadCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::advanceReplayBudgetOnCommandBuffer(
            cancelledUploadCommandBuffer,
            activeReplayResources,
            activeReplayPersistence,
            activeReplayWorld,
            activeReplayPersistence.replayStepBudgetPerFrame
        );
        const bool completedBeforeSubmissionCommit = render::simulation::completePendingArrivalProbeIfReady(
            activeReplayResources, activeReplayPersistence, activeReplayWorld
        );
        const bool pendingSnapshotActive = activeReplayPersistence.replayState.pendingSubmissionSnapshot.isValid;

        SDL_CancelGPUCommandBuffer(cancelledUploadCommandBuffer);
        render::simulation::rollbackPendingReplaySubmission(
            activeReplayResources, activeReplayPersistence, &activeReplayWorld
        );

        const bool completedAfterCancelledSubmission = render::simulation::completePendingArrivalProbeIfReady(
            activeReplayResources, activeReplayPersistence, activeReplayWorld
        );
        if (completedBeforeSubmissionCommit ||
            !pendingSnapshotActive ||
            completedAfterCancelledSubmission ||
            activeReplayPersistence.replayState.pendingSubmissionSnapshot.isValid ||
            !activeReplayPersistence.replayState.isActive ||
            activeReplayPersistence.replayState.awaitingArrivalProbe ||
            !activeReplayPersistence.replayState.hasDepartureBoundaryLedger ||
            activeReplayPersistence.replayState.replayEventCursor != checkpointEventIndex ||
            activeReplayPersistence.replayState.shiftHistoryCursor != checkpointShiftCount ||
            !activeReplayWorld.pendingSurfaceTransition.isReplayInProgress ||
            activeReplayWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 active replay cancelled upload rollback): beforeCommit=%d pending=%d afterCancel=%d active=%d awaitingProbe=%d hasLedger=%d cursor=(%llu,%zu) expected=(%llu,%zu) view=%d\n",
                completedBeforeSubmissionCommit ? 1 : 0,
                pendingSnapshotActive ? 1 : 0,
                completedAfterCancelledSubmission ? 1 : 0,
                activeReplayPersistence.replayState.isActive ? 1 : 0,
                activeReplayPersistence.replayState.awaitingArrivalProbe ? 1 : 0,
                activeReplayPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
                static_cast<unsigned long long>(activeReplayPersistence.replayState.replayEventCursor),
                activeReplayPersistence.replayState.shiftHistoryCursor,
                static_cast<unsigned long long>(checkpointEventIndex),
                checkpointShiftCount,
                static_cast<int>(activeReplayWorld.activeViewMode)
            );
            render::simulation::releaseGpuSimulationResources(activeReplayResources);
            return false;
        }
    }

    // Now submit the retried departure ledger upload with a real fence and verify bit-exact recovery.
    {
        SDL_GPUCommandBuffer* recoveryCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::advanceReplayBudgetOnCommandBuffer(
            recoveryCommandBuffer,
            activeReplayResources,
            activeReplayPersistence,
            activeReplayWorld,
            activeReplayPersistence.replayStepBudgetPerFrame
        );
        submitCommandBufferAndWait(graphicsDevice, recoveryCommandBuffer);
        render::simulation::commitPendingReplaySubmission(activeReplayPersistence);
    }
    const bool completedAfterRecovery = render::simulation::completePendingArrivalProbeIfReady(
        activeReplayResources, activeReplayPersistence, activeReplayWorld
    );
    std::vector<engine::gpu::GpuSurfaceCellState> recoveredActiveSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> recoveredActiveBoundaryLedger{};
    const bool downloadedRecovered =
        render::simulation::downloadActiveSurfaceStates(activeReplayResources, recoveredActiveSurfaceStates) &&
        render::simulation::downloadSurfaceBoundaryLedger(activeReplayResources, recoveredActiveBoundaryLedger);
    render::simulation::releaseGpuSimulationResources(activeReplayResources);

    if (!completedAfterRecovery ||
        !downloadedRecovered ||
        activeReplayPersistence.replayState.isActive ||
        activeReplayPersistence.replayState.awaitingArrivalProbe ||
        activeReplayPersistence.replayState.hasDepartureBoundaryLedger ||
        activeReplayWorld.pendingSurfaceTransition.isReplayInProgress ||
        activeReplayWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 P2 active replay recovery completion): completed=%d downloaded=%d active=%d view=%d\n",
            completedAfterRecovery ? 1 : 0,
            downloadedRecovered ? 1 : 0,
            activeReplayPersistence.replayState.isActive ? 1 : 0,
            static_cast<int>(activeReplayWorld.activeViewMode)
        );
        return false;
    }
    if (!verifyAllDomainsBitIdentical(
            "active replay branch",
            expectedActiveSurfaceStates,
            recoveredActiveSurfaceStates,
            expectedActiveBoundaryLedger,
            recoveredActiveBoundaryLedger
        )) {
        return false;
    }
    std::printf(
        "[test-gpu] #107 P2 Path B active-replay ledger upload failure & retry: checkpoint=(event=%llu, shift=%zu) | deferred=1 | retryBitExact=1 (D3 events=%.0f, H=%.6e, rad=%.3f)\n",
        static_cast<unsigned long long>(checkpointEventIndex),
        checkpointShiftCount,
        recoveredActiveBoundaryLedger[3].accountingEventCount,
        readSurfaceBoundaryEnthalpyKelvinCubicMeters(recoveredActiveBoundaryLedger[3]),
        readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(recoveredActiveBoundaryLedger[3])
    );
    return true;
}

} // namespace derivean::application::test::surface::persistence
