// Cohesive nearby landing transaction protecting and moving authoritative surface buffers before publishing arrival (283 lines).
#include "surface/landing/fn/ShiftToNearbySurfaceRegion.hpp"
#include "replay/fn/CommitSurfaceReplayFrame.hpp"

#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "replay/fn/ResolvePlanetSnapshotEpoch.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "replay/fn/VisitedSurfaceRegions.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "replay/fn/CompactSurfaceShiftHistory.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "surface/fn/DispatchSurfaceShift.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cmath>
#include <cstdio>
#include <utility>

namespace derivean::render::simulation {

bool shiftToNearbySurfaceRegion(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    const engine::voxel::SurfaceAnchor& committedDepartingAnchor,
    double nearbyShiftDeltaEastMeters,
    double nearbyShiftDeltaNorthMeters,
    std::uint64_t executedStepCount,
    bool wasReplayActive
) {
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    const bool needsBlockingPlanetSync = !hasCurrentPlanetSnapshot(resources, worldState);
    if (needsBlockingPlanetSync && !syncCurrentPlanetStateBlocking(resources, worldState)) {
        std::fprintf(stderr, "[render] Nearby landing is waiting for a usable planetary snapshot.\n");
        return false;
    }
    const std::uint64_t nearbySnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        targetAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch nearbySpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            targetAnchor,
            nearbySnapshotEpoch,
            persistence.recordedPlanetCellSnapshots
        );
    const glm::vec4 fallbackState{
        0.0f,
        static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
        static_cast<float>(
            derivean::simulation::material::computeGpuMaterialTableIndex(worldState.currentPlanetState.primaryFluidMaterial)
        ),
        static_cast<float>(anchorSample.bedrockElevationMeters),
    };
    // A queued redirect follows the previous scheduled anchor even while GPU replay is still catching up.
    const bool changesHostingPlanetCell = targetAnchor.hostingPlanetCellIndex !=
        committedDepartingAnchor.hostingPlanetCellIndex;
    const SurfaceAnchorInteriorColumn targetInteriorColumn = changesHostingPlanetCell
        ? sampleAuthoritativeHostInteriorColumn(worldState, targetAnchor)
        : SurfaceAnchorInteriorColumn{};

    auto expectedPostRemaindersEast = wasReplayActive
        ? (persistence.activeRegionHistory.appliedShifts.empty()
               ? persistence.activeRegionHistory.creationDomainShiftRemainderEastMeters
               : persistence.activeRegionHistory.appliedShifts.back().postShiftRemainderEastMeters)
        : resources.domainShiftRemainderEastMeters;
    auto expectedPostRemaindersNorth = wasReplayActive
        ? (persistence.activeRegionHistory.appliedShifts.empty()
               ? persistence.activeRegionHistory.creationDomainShiftRemainderNorthMeters
               : persistence.activeRegionHistory.appliedShifts.back().postShiftRemainderNorthMeters)
        : resources.domainShiftRemainderNorthMeters;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double spacingMeters = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[domainIndex]);
        expectedPostRemaindersEast[domainIndex] += nearbyShiftDeltaEastMeters;
        expectedPostRemaindersNorth[domainIndex] += nearbyShiftDeltaNorthMeters;
        expectedPostRemaindersEast[domainIndex] -=
            std::round(expectedPostRemaindersEast[domainIndex] / spacingMeters) * spacingMeters;
        expectedPostRemaindersNorth[domainIndex] -=
            std::round(expectedPostRemaindersNorth[domainIndex] / spacingMeters) * spacingMeters;
    }
    const RecordedSurfaceShift nearbyShift{
        executedStepCount,
        nearbyShiftDeltaEastMeters,
        nearbyShiftDeltaNorthMeters,
        fallbackState,
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        targetAnchor,
        targetInteriorColumn,
        nearbySnapshotEpoch,
        worldState.currentPlanetState.primaryFluidMaterial,
        expectedPostRemaindersEast,
        expectedPostRemaindersNorth,
        changesHostingPlanetCell,
        nearbySpatialPatch.hasSpatialSamples,
    };

    // If the departing site is still catching up via an active replay (#72, #81), keep that replay running
    // with its historical replayAnchor and schedule this nearby shift at the target epoch.
    if (wasReplayActive) {
        persistence.activeRegionHistory.currentAnchor = targetAnchor;
        persistence.activeRegionHistory.appliedShifts.push_back(nearbyShift);
        upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);
        persistence.replayState.replayShifts.push_back(nearbyShift);
        if (needsBlockingPlanetSync) {
            persistence.replayState.deferReplayWorkThisFrame = true;
        }
        worldState.surfaceAnchor = targetAnchor;
        worldState.surfaceAnchorGeneration += 1ULL;
        worldState.pendingCrosshairTeleport = false;
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
        return true;
    }

    const std::uint32_t savedActiveSurfaceBufferIndex = resources.activeSurfaceBufferIndex;
    const std::uint32_t savedActiveBoundaryLedgerBufferIndex = resources.activeDomainBoundaryLedgerBufferIndex;
    const std::uint32_t savedActiveAnchorInteriorBufferIndex = resources.activeSurfaceAnchorInteriorBufferIndex;
    const std::uint32_t savedProtectedSurfaceBufferIndex = resources.protectedPreRecordSurfaceBufferIndex;
    const std::uint32_t savedProtectedBoundaryLedgerBufferIndex =
        resources.protectedPreRecordDomainBoundaryLedgerBufferIndex;
    const std::uint32_t savedProtectedAnchorInteriorBufferIndex =
        resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex;
    const auto savedRemainderEastMeters = resources.domainShiftRemainderEastMeters;
    const auto savedRemainderNorthMeters = resources.domainShiftRemainderNorthMeters;
    std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> savedSiteMaterializationStates;
    std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> savedSiteMaterializedModificationCounts;
    savedSiteMaterializationStates.reserve(persistence.persistentModifiedSites.size());
    savedSiteMaterializedModificationCounts.reserve(persistence.persistentModifiedSites.size());
    for (const auto& site : persistence.persistentModifiedSites) {
        savedSiteMaterializationStates.push_back(site.domainMaterializationState);
        savedSiteMaterializedModificationCounts.push_back(site.materializedModificationCountPerDomain);
    }
    auto restorePathCProtectedBufferSlots = [&]() noexcept {
        resources.protectedPreRecordSurfaceBufferIndex = savedProtectedSurfaceBufferIndex;
        resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = savedProtectedBoundaryLedgerBufferIndex;
        resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex = savedProtectedAnchorInteriorBufferIndex;
    };
    auto rollbackPathC = [&]() noexcept {
        restorePathCProtectedBufferSlots();
        resources.activeSurfaceBufferIndex = savedActiveSurfaceBufferIndex;
        resources.activeDomainBoundaryLedgerBufferIndex = savedActiveBoundaryLedgerBufferIndex;
        resources.activeSurfaceAnchorInteriorBufferIndex = savedActiveAnchorInteriorBufferIndex;
        resources.domainShiftRemainderEastMeters = savedRemainderEastMeters;
        resources.domainShiftRemainderNorthMeters = savedRemainderNorthMeters;
        const std::size_t restoreCount = std::min(
            savedSiteMaterializationStates.size(),
            persistence.persistentModifiedSites.size()
        );
        for (std::size_t siteIndex = 0U; siteIndex < restoreCount; ++siteIndex) {
            persistence.persistentModifiedSites[siteIndex].domainMaterializationState =
                savedSiteMaterializationStates[siteIndex];
            persistence.persistentModifiedSites[siteIndex].materializedModificationCountPerDomain =
                savedSiteMaterializedModificationCounts[siteIndex];
        }
    };

    if (!preparePersistentModifiedSitesForAnchor(resources, persistence, worldState, targetAnchor)) {
        rollbackPathC();
        return false;
    }
    const engine::gpu::GpuCrustReliefParams nearbyCrustRelief =
        engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, targetAnchor);
    const double fallbackFloorTemperatureKelvin =
        worldState.planetConfiguration.enableRadiativeCoolingToSpace
            ? std::min(
                  worldState.planetConfiguration.minimumTemperatureKelvin,
                  worldState.planetConfiguration.spaceBackgroundTemperatureKelvin
              )
            : worldState.planetConfiguration.minimumTemperatureKelvin;
    SDL_GPUCommandBuffer* shiftCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice);
    if (shiftCommandBuffer == nullptr) {
        std::fprintf(
            stderr,
            "[render] Path C failed to acquire GPU command buffer; deferring nearby landing transition.\n"
        );
        rollbackPathC();
        return false;
    }
    resources.protectedPreRecordSurfaceBufferIndex = savedActiveSurfaceBufferIndex;
    resources.protectedPreRecordDomainBoundaryLedgerBufferIndex = savedActiveBoundaryLedgerBufferIndex;
    resources.protectedPreRecordSurfaceAnchorInteriorBufferIndex = savedActiveAnchorInteriorBufferIndex;
    // The surface shift and any host replacement commit as one preflight-validated GPU transaction.
    if (!dispatchSurfaceShift(
            shiftCommandBuffer,
            resources,
            nearbyShiftDeltaEastMeters,
            nearbyShiftDeltaNorthMeters,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            &nearbySpatialPatch,
            &nearbyCrustRelief,
            nearbyShift.updatesInteriorColumn ? &nearbyShift.targetInteriorColumn : nullptr,
            fallbackFloorTemperatureKelvin
        )) {
        std::fprintf(
            stderr,
            "[render] Path C GPU interior upload or shift dispatch failed; rolling back active buffer and pending transition.\n"
        );
        SDL_CancelGPUCommandBuffer(shiftCommandBuffer);
        rollbackPathC();
        return false;
    }
    if (!compositePersistentModifiedSitesOnCommandBuffer(
            shiftCommandBuffer, resources, persistence, worldState, targetAnchor, false
        )) {
        std::fprintf(
            stderr,
            "[render] Path C persistent site composite failed; rolling back active buffer and pending transition.\n"
        );
        SDL_CancelGPUCommandBuffer(shiftCommandBuffer);
        if (resources.failedSurfaceWriteCommandBuffer == shiftCommandBuffer) {
            resources.failedSurfaceWriteCommandBuffer = nullptr;
        }
        rollbackPathC();
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(shiftCommandBuffer);
    if (fence == nullptr) {
        std::fprintf(
            stderr,
            "[render] Path C GPU shift submission failed; rolling back active buffer and pending transition.\n"
        );
        rollbackPathC();
        return false;
    }
    SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U);
    SDL_ReleaseGPUFence(resources.gpuDevice, fence);
    restorePathCProtectedBufferSlots();

    worldState.surfaceAnchor = targetAnchor;
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    persistence.activeRegionHistory.currentAnchor = targetAnchor;
    persistence.activeRegionHistory.hasDepartureBoundaryLedger = false;
    persistence.activeRegionHistory.appliedShifts.push_back(nearbyShift);
    const bool isArrivalProbeReady = publishAuthoritativeGpuOriginFootProbe(resources, worldState, true);
    if (isArrivalProbeReady) {
        // Complete the departure capture before compaction can read the resident interior into shared staging.
        advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
    }
    if (compactActiveRegionShiftHistoryIfFullyEvicted(persistence, &resources)) {
        compactCommittedSimulationEventLedger(persistence);
    }
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    if (isArrivalProbeReady) {
        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    } else {
        persistence.replayState = PendingSurfaceReplayState{};
        persistence.replayState.isActive = true;
        persistence.replayState.awaitingArrivalProbe = true;
        persistence.replayState.replayEventCursor = executedStepCount;
        persistence.replayState.replayStartEventIndex = executedStepCount;
        persistence.replayState.replayAnchor = targetAnchor;
        worldState.pendingSurfaceTransition.isReplayInProgress = true;
        worldState.pendingSurfaceTransition.replayProgressFraction = 0.99;
        worldState.activeViewMode = engine::camera::ViewMode::OrbitalGlobe;
    }
    return true;
}

} // namespace derivean::render::simulation
