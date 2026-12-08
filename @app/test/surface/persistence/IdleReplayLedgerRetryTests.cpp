// Zero-work eviction replay preserves and retries its departure ledger even without pending evolution (340 lines).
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
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "surface/fn/TransferSurfaceBuffers.hpp"
#include "surface/fn/InitializeSurfaceDomains.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "replay/fn/ResetSurfaceRegionPersistence.hpp"
#include "surface/landing/fn/PreparePendingSurfaceTransition.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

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

// Branch 2 (#107 P2 zero-replay-work branch): evicted site with zero pending events and zero shifts,
// non-zero captured D0..D3 departure boundary ledger, missing ledgerUploadStagingBuffer on restore upload ->
// preserve checkpoint & cursors, defer landing completion, retry after buffer restoration -> bit-exact cells & D0..D3 ledger.
bool verifyIdleReplayLedgerRetry(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState zeroWorkWorld = engine::world::createInitialSimulationWorld(42ULL);
    zeroWorkWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(zeroWorkWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationResources zeroWorkResources{};
    if (!render::simulation::initializeGpuSimulationResources(graphicsDevice, zeroWorkWorld, zeroWorkResources)) {
        return false;
    }
    zeroWorkResources.activeRecordingCommandBuffer = nullptr;
    zeroWorkResources.preRecordPlanetElapsedSeconds = zeroWorkWorld.elapsedSimulationSeconds;
    zeroWorkResources.preRecordPlanetStepCount = zeroWorkWorld.completedSimulationSteps;
    zeroWorkResources.gpuPlanetCommittedElapsedSeconds = zeroWorkWorld.elapsedSimulationSeconds;
    zeroWorkResources.gpuPlanetCommittedStepCount = zeroWorkWorld.completedSimulationSteps;
    if (!render::simulation::publishAuthoritativeGpuOriginFootProbe(zeroWorkResources, zeroWorkWorld, false)) {
        render::simulation::releaseGpuSimulationResources(zeroWorkResources);
        return false;
    }

    render::simulation::SurfaceRegionPersistenceState zeroWorkPersistence{};
    render::simulation::resetSurfaceRegionPersistence(zeroWorkPersistence, zeroWorkWorld, true);

    const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        expectedZeroWorkBoundaryLedger = {{
            {1.25e5f, 3.125e8f, -412.5f, 17.0f},
            {2.50e6f, 6.250e9f, -5184.25f, 41.0f},
            {4.75e7f, 1.1875e11f, -64210.75f, 103.0f},
            {9.50e8f, 2.426733e12f, -830458.938f, 242.0f},
        }};
    if (!render::simulation::uploadSurfaceBoundaryLedgerBlocking(zeroWorkResources, expectedZeroWorkBoundaryLedger)) {
        render::simulation::releaseGpuSimulationResources(zeroWorkResources);
        return false;
    }

    const auto originAnchorDirection = zeroWorkWorld.surfaceAnchor.anchorDirection;
    std::vector<engine::gpu::GpuSurfaceCellState> expectedZeroWorkSurfaceStates;
    if (!render::simulation::downloadActiveSurfaceStates(zeroWorkResources, expectedZeroWorkSurfaceStates)) {
        render::simulation::releaseGpuSimulationResources(zeroWorkResources);
        return false;
    }

    // Depart and evict origin site so visitedRegionHistories records its exact departure ledger with 0 shifts & 0 events.
    for (const auto& distantDirection : distantEvictionDirections) {
        engine::world::switchActiveViewMode(zeroWorkWorld, engine::camera::ViewMode::OrbitalGlobe);
        engine::world::landAtPlanetDirection(zeroWorkWorld, distantDirection);
        render::simulation::preparePendingSurfaceTransition(zeroWorkResources, zeroWorkPersistence, zeroWorkWorld);
    }

    const render::simulation::VisitedSurfaceRegionHistory* evictedOriginHistory = nullptr;
    for (const auto& visitedHistory : zeroWorkPersistence.visitedRegionHistories) {
        const double cosineAngle = std::clamp(
            derivean::simulation::math::computeDotProduct(
                visitedHistory.currentAnchor.anchorDirection,
                originAnchorDirection
            ),
            -1.0,
            1.0
        );
        if (std::acos(cosineAngle) * zeroWorkWorld.planetConfiguration.planetRadiusMeters < 1.0) {
            evictedOriginHistory = &visitedHistory;
            break;
        }
    }
    if (evictedOriginHistory == nullptr ||
        !evictedOriginHistory->hasDepartureBoundaryLedger ||
        !evictedOriginHistory->appliedShifts.empty() ||
        evictedOriginHistory->creationEventIndex !=
            render::simulation::computeCommittedSimulationEventCount(zeroWorkPersistence.committedSimulationEvents)) {
        std::fprintf(stderr, "[test-gpu] FAILED (#107 P2 zero-work setup): evicted zero-work history missing.\n");
        render::simulation::releaseGpuSimulationResources(zeroWorkResources);
        return false;
    }

    // Execute Path B GPU domain initialization (which resets the GPU boundary ledger to zeros), then invoke
    // queueOrCompleteSurfaceReplay with ledgerUploadStagingBuffer == nullptr on the zero-replay-work branch.
    engine::gpu::SurfacePlanetSpatialPatch creationSpatialPatch{};
    if (evictedOriginHistory->hasCreationSpatialPatch) {
        creationSpatialPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
            zeroWorkWorld.planetGrid,
            zeroWorkWorld.planetConfiguration,
            evictedOriginHistory->creationAnchor,
            evictedOriginHistory->creationPlanetSnapshotEpoch,
            zeroWorkPersistence.recordedPlanetCellSnapshots
        );
    }
    if (!render::simulation::initializeSurfaceDomainsAndResetLedgerOnGpu(
            zeroWorkResources,
            zeroWorkWorld.planetConfiguration,
            evictedOriginHistory->creationAnchorSpecificEnthalpyEquivalentKelvin,
            evictedOriginHistory->creationPrimaryMaterial,
            evictedOriginHistory->creationAnchor,
            evictedOriginHistory->creationElapsedTimeSeconds,
            evictedOriginHistory->creationThermalColumnDepthMeters,
            creationSpatialPatch.hasSpatialSamples ? &creationSpatialPatch : nullptr,
            evictedOriginHistory->creationInteriorColumn,
            true
        )) {
        render::simulation::releaseGpuSimulationResources(zeroWorkResources);
        return false;
    }

    zeroWorkPersistence.replayState = render::simulation::PendingSurfaceReplayState{};
    zeroWorkPersistence.activeRegionHistory = *evictedOriginHistory;
    zeroWorkWorld.surfaceAnchor = evictedOriginHistory->currentAnchor;
    zeroWorkWorld.surfaceAnchorGeneration += 1ULL;
    zeroWorkResources.domainShiftRemainderEastMeters = evictedOriginHistory->creationDomainShiftRemainderEastMeters;
    zeroWorkResources.domainShiftRemainderNorthMeters = evictedOriginHistory->creationDomainShiftRemainderNorthMeters;
    engine::world::switchActiveViewMode(zeroWorkWorld, engine::camera::ViewMode::OrbitalGlobe);

    const std::uint64_t zeroWorkExecutedStepCount =
        render::simulation::computeCommittedSimulationEventCount(zeroWorkPersistence.committedSimulationEvents);
    SDL_GPUTransferBuffer* savedLedgerUploadStagingBuffer = zeroWorkResources.ledgerUploadStagingBuffer;
    zeroWorkResources.ledgerUploadStagingBuffer = nullptr;

    render::simulation::queueOrCompleteSurfaceReplay(
        zeroWorkResources,
        zeroWorkPersistence,
        zeroWorkWorld,
        evictedOriginHistory->creationAnchor,
        evictedOriginHistory->creationEventIndex,
        zeroWorkExecutedStepCount,
        evictedOriginHistory->appliedShifts,
        true
    );

    const bool completedImmediatelyDespiteFailure = render::simulation::completePendingArrivalProbeIfReady(
        zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
    );
    if (completedImmediatelyDespiteFailure ||
        !zeroWorkPersistence.replayState.isActive ||
        zeroWorkPersistence.replayState.awaitingArrivalProbe ||
        !zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ||
        zeroWorkPersistence.replayState.replayEventCursor != zeroWorkExecutedStepCount ||
        zeroWorkPersistence.replayState.shiftHistoryCursor != 0U ||
        !zeroWorkWorld.pendingSurfaceTransition.isReplayInProgress ||
        zeroWorkWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
        zeroWorkResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 P2 zero-work immediate fault): completed=%d active=%d awaitingProbe=%d hasLedger=%d cursor=(%llu,%zu) view=%d\n",
            completedImmediatelyDespiteFailure ? 1 : 0,
            zeroWorkPersistence.replayState.isActive ? 1 : 0,
            zeroWorkPersistence.replayState.awaitingArrivalProbe ? 1 : 0,
            zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
            static_cast<unsigned long long>(zeroWorkPersistence.replayState.replayEventCursor),
            zeroWorkPersistence.replayState.shiftHistoryCursor,
            static_cast<int>(zeroWorkWorld.activeViewMode)
        );
        render::simulation::releaseGpuSimulationResources(zeroWorkResources);
        return false;
    }

    // Verify an additional retry frame while staging buffer is still missing stays deferred with checkpoint intact.
    {
        SDL_GPUCommandBuffer* failingRetryCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::advanceReplayBudgetOnCommandBuffer(
            failingRetryCommandBuffer,
            zeroWorkResources,
            zeroWorkPersistence,
            zeroWorkWorld,
            zeroWorkPersistence.replayStepBudgetPerFrame
        );
        submitCommandBufferAndWait(graphicsDevice, failingRetryCommandBuffer);
        render::simulation::commitPendingReplaySubmission(zeroWorkPersistence);
    }
    const bool completedOnStillBrokenRetry = render::simulation::completePendingArrivalProbeIfReady(
        zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
    );
    if (completedOnStillBrokenRetry ||
        !zeroWorkPersistence.replayState.isActive ||
        zeroWorkPersistence.replayState.awaitingArrivalProbe ||
        !zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ||
        zeroWorkPersistence.replayState.replayEventCursor != zeroWorkExecutedStepCount ||
        zeroWorkPersistence.replayState.shiftHistoryCursor != 0U ||
        zeroWorkWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
        zeroWorkResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
        std::fprintf(stderr, "[test-gpu] FAILED (#107 P2 zero-work repeated fault): replay state corrupted.\n");
        render::simulation::releaseGpuSimulationResources(zeroWorkResources);
        return false;
    }

    // Restore staging buffer, cancel the first recorded retry upload command buffer, verify rollback preserves
    // hasDepartureBoundaryLedger and defers arrival, then complete cleanly with a real submitted fence (#107 P2).
    zeroWorkResources.ledgerUploadStagingBuffer = savedLedgerUploadStagingBuffer;
    {
        SDL_GPUCommandBuffer* cancelledZeroWorkCommandBuffer =
            SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::advanceReplayBudgetOnCommandBuffer(
            cancelledZeroWorkCommandBuffer,
            zeroWorkResources,
            zeroWorkPersistence,
            zeroWorkWorld,
            zeroWorkPersistence.replayStepBudgetPerFrame
        );
        const bool completedBeforeZeroWorkCommit = render::simulation::completePendingArrivalProbeIfReady(
            zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
        );
        const bool zeroWorkPendingSnapshotActive =
            zeroWorkPersistence.replayState.pendingSubmissionSnapshot.isValid;

        SDL_CancelGPUCommandBuffer(cancelledZeroWorkCommandBuffer);
        render::simulation::rollbackPendingReplaySubmission(
            zeroWorkResources, zeroWorkPersistence, &zeroWorkWorld
        );

        const bool completedAfterZeroWorkCancel = render::simulation::completePendingArrivalProbeIfReady(
            zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
        );
        if (completedBeforeZeroWorkCommit ||
            !zeroWorkPendingSnapshotActive ||
            completedAfterZeroWorkCancel ||
            zeroWorkPersistence.replayState.pendingSubmissionSnapshot.isValid ||
            !zeroWorkPersistence.replayState.isActive ||
            zeroWorkPersistence.replayState.awaitingArrivalProbe ||
            !zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ||
            zeroWorkPersistence.replayState.replayEventCursor != zeroWorkExecutedStepCount ||
            zeroWorkPersistence.replayState.shiftHistoryCursor != 0U ||
            zeroWorkWorld.activeViewMode != engine::camera::ViewMode::OrbitalGlobe) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#107 P2 zero-work cancelled upload rollback): beforeCommit=%d pending=%d afterCancel=%d active=%d hasLedger=%d view=%d\n",
                completedBeforeZeroWorkCommit ? 1 : 0,
                zeroWorkPendingSnapshotActive ? 1 : 0,
                completedAfterZeroWorkCancel ? 1 : 0,
                zeroWorkPersistence.replayState.isActive ? 1 : 0,
                zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ? 1 : 0,
                static_cast<int>(zeroWorkWorld.activeViewMode)
            );
            render::simulation::releaseGpuSimulationResources(zeroWorkResources);
            return false;
        }
    }
    {
        SDL_GPUCommandBuffer* recoveryCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        render::simulation::advanceReplayBudgetOnCommandBuffer(
            recoveryCommandBuffer,
            zeroWorkResources,
            zeroWorkPersistence,
            zeroWorkWorld,
            zeroWorkPersistence.replayStepBudgetPerFrame
        );
        submitCommandBufferAndWait(graphicsDevice, recoveryCommandBuffer);
        render::simulation::commitPendingReplaySubmission(zeroWorkPersistence);
    }
    const bool completedAfterRecovery = render::simulation::completePendingArrivalProbeIfReady(
        zeroWorkResources, zeroWorkPersistence, zeroWorkWorld
    );
    std::vector<engine::gpu::GpuSurfaceCellState> recoveredZeroWorkSurfaceStates;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> recoveredZeroWorkBoundaryLedger{};
    const bool downloadedRecovered =
        render::simulation::downloadActiveSurfaceStates(zeroWorkResources, recoveredZeroWorkSurfaceStates) &&
        render::simulation::downloadSurfaceBoundaryLedger(zeroWorkResources, recoveredZeroWorkBoundaryLedger);
    render::simulation::releaseGpuSimulationResources(zeroWorkResources);

    if (!completedAfterRecovery ||
        !downloadedRecovered ||
        zeroWorkPersistence.replayState.isActive ||
        zeroWorkPersistence.replayState.awaitingArrivalProbe ||
        zeroWorkPersistence.replayState.hasDepartureBoundaryLedger ||
        zeroWorkWorld.pendingSurfaceTransition.isReplayInProgress ||
        zeroWorkWorld.activeViewMode != engine::camera::ViewMode::SurfaceVoxels) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#107 P2 zero-work recovery completion): completed=%d downloaded=%d active=%d view=%d\n",
            completedAfterRecovery ? 1 : 0,
            downloadedRecovered ? 1 : 0,
            zeroWorkPersistence.replayState.isActive ? 1 : 0,
            static_cast<int>(zeroWorkWorld.activeViewMode)
        );
        return false;
    }
    if (!verifyAllDomainsBitIdentical(
            "zero-replay-work branch",
            expectedZeroWorkSurfaceStates,
            recoveredZeroWorkSurfaceStates,
            expectedZeroWorkBoundaryLedger,
            recoveredZeroWorkBoundaryLedger
        )) {
        return false;
    }
    std::printf(
        "[test-gpu] #107 P2 Path B zero-replay-work ledger upload failure & retry: deferred=1 | retryBitExact=1 (D0..D3 events=%.0f/%.0f/%.0f/%.0f)\n",
        recoveredZeroWorkBoundaryLedger[0].accountingEventCount,
        recoveredZeroWorkBoundaryLedger[1].accountingEventCount,
        recoveredZeroWorkBoundaryLedger[2].accountingEventCount,
        recoveredZeroWorkBoundaryLedger[3].accountingEventCount
    );
    return true;
}

} // namespace derivean::application::test::surface::persistence
