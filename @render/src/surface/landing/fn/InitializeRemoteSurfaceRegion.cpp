#include "surface/landing/fn/InitializeRemoteSurfaceRegion.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "replay/fn/ResolvePlanetSnapshotEpoch.hpp"
#include "planet/fn/ReadPlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "replay/fn/VisitedSurfaceRegions.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "surface/modification/fn/SurfaceLocalModificationPersistence.hpp"
#include "surface/fn/InitializeSurfaceDomains.hpp"
#include "surface/fn/PublishOriginFootProbe.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"
#include <cstdio>

namespace derivean::render::simulation {

bool initializeRemoteSurfaceRegion(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    std::uint64_t executedStepCount
) {
    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    if (!hasCurrentPlanetSnapshot(resources, worldState) && !syncCurrentPlanetStateBlocking(resources, worldState)) {
        std::fprintf(stderr, "[render] New landing is waiting for a usable planetary snapshot.\n");
        return false;
    }
    const std::uint64_t newRegionSnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence, worldState);
    const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        targetAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch newSpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
            worldState.planetGrid,
            worldState.planetConfiguration,
            worldState.currentPlanetState,
            targetAnchor,
            newRegionSnapshotEpoch,
            persistence.recordedPlanetCellSnapshots
        );
    const SurfaceAnchorInteriorColumn newInteriorColumn =
        sampleAuthoritativeHostInteriorColumn(worldState, targetAnchor);
    if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
            resources,
            worldState.planetConfiguration,
            anchorSample.specificEnthalpyEquivalentKelvin,
            worldState.currentPlanetState.primaryFluidMaterial,
            targetAnchor,
            worldState.elapsedSimulationSeconds,
            anchorSample.fluidDepthMeters,
            newSpatialPatch.hasSpatialSamples ? &newSpatialPatch : nullptr,
            newInteriorColumn,
            true
        )) {
        std::fprintf(
            stderr,
            "[render] Path D GPU surface domain initialization failed; preserving departing surface and pending transition.\n"
        );
        return false;
    }

    persistence.replayState = PendingSurfaceReplayState{};
    worldState.surfaceAnchor = targetAnchor;
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    resources.domainShiftRemainderEastMeters.fill(0.0);
    resources.domainShiftRemainderNorthMeters.fill(0.0);
    const auto newRegionCreationClock = engine::world::readWorldSimulationClock(worldState);
    persistence.activeRegionHistory = VisitedSurfaceRegionHistory{
        targetAnchor,
        targetAnchor,
        executedStepCount,
        derivean::simulation::time::toTotalSeconds(newRegionCreationClock),
        anchorSample.specificEnthalpyEquivalentKelvin,
        anchorSample.fluidDepthMeters,
        worldState.currentPlanetState.primaryFluidMaterial,
        newInteriorColumn,
        newRegionSnapshotEpoch,
        newSpatialPatch.hasSpatialSamples,
        {},
        {},
        {},
    };
    persistence.activeRegionHistory.creationElapsedClock = newRegionCreationClock;
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    persistence.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    worldState.activeSurfaceBufferMacroEpoch = worldState.orbitalMacroEpoch;
    bool pathDSiteCompositeSucceeded = true;
    if (!persistence.persistentModifiedSites.empty()) {
        for (auto& site : persistence.persistentModifiedSites) {
            site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
            site.materializedModificationCountPerDomain.fill(0U);
        }
        if (doesAnchorNeedPersistentSiteCompositing(persistence, worldState, targetAnchor)) {
            pathDSiteCompositeSucceeded = false;
            if (preparePersistentModifiedSitesForAnchor(resources, persistence, worldState, targetAnchor)) {
                if (SDL_GPUCommandBuffer* compositeCommandBuffer = SDL_AcquireGPUCommandBuffer(resources.gpuDevice)) {
                    if (compositePersistentModifiedSitesOnCommandBuffer(
                            compositeCommandBuffer, resources, persistence, worldState, targetAnchor, false
                        )) {
                        if (SDL_GPUFence* compositeFence =
                                SDL_SubmitGPUCommandBufferAndAcquireFence(compositeCommandBuffer)) {
                            SDL_WaitForGPUFences(resources.gpuDevice, true, &compositeFence, 1U);
                            SDL_ReleaseGPUFence(resources.gpuDevice, compositeFence);
                            pathDSiteCompositeSucceeded = true;
                        } else {
                            for (auto& site : persistence.persistentModifiedSites) {
                                site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
                                site.materializedModificationCountPerDomain.fill(0U);
                            }
                        }
                    } else {
                        SDL_CancelGPUCommandBuffer(compositeCommandBuffer);
                        for (auto& site : persistence.persistentModifiedSites) {
                            site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
                            site.materializedModificationCountPerDomain.fill(0U);
                        }
                    }
                }
            }
        }
    }
    if (pathDSiteCompositeSucceeded && publishAuthoritativeGpuOriginFootProbe(resources, worldState, true)) {
        worldState.pendingSurfaceTransition.isReplayInProgress = false;
        worldState.pendingSurfaceTransition.replayProgressFraction = 1.0;
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
        advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
    } else {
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
