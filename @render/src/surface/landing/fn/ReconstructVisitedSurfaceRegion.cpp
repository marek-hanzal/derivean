#include "surface/landing/fn/ReconstructVisitedSurfaceRegion.hpp"
#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "surface/fn/InitializeSurfaceDomains.hpp"
#include <cstdio>

namespace derivean::render::simulation {

bool reconstructVisitedSurfaceRegion(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    const VisitedSurfaceRegionHistory& evictedHistory,
    std::uint64_t executedStepCount
) {
    engine::gpu::SurfacePlanetSpatialPatch creationSpatialPatch{};
    if (evictedHistory.hasCreationSpatialPatch) {
        creationSpatialPatch = engine::gpu::reconstructSurfacePlanetSpatialPatchFromSnapshots(
            worldState.planetGrid,
            worldState.planetConfiguration,
            evictedHistory.creationAnchor,
            evictedHistory.creationPlanetSnapshotEpoch,
            persistence.recordedPlanetCellSnapshots
        );
    }
    if (!initializeSurfaceDomainsAndResetLedgerOnGpu(
            resources,
            worldState.planetConfiguration,
            evictedHistory.creationAnchorSpecificEnthalpyEquivalentKelvin,
            evictedHistory.creationPrimaryMaterial,
            evictedHistory.creationAnchor,
            evictedHistory.creationElapsedTimeSeconds,
            evictedHistory.creationThermalColumnDepthMeters,
            creationSpatialPatch.hasSpatialSamples ? &creationSpatialPatch : nullptr,
            evictedHistory.creationInteriorColumn,
            false
        )) {
        std::fprintf(
            stderr,
            "[render] Path B GPU surface domain initialization failed; preserving departing surface and pending transition.\n"
        );
        return false;
    }

    persistence.replayState = PendingSurfaceReplayState{};
    persistence.activeRegionHistory = evictedHistory;
    worldState.surfaceAnchor = evictedHistory.currentAnchor;
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    resources.domainShiftRemainderEastMeters = evictedHistory.creationDomainShiftRemainderEastMeters;
    resources.domainShiftRemainderNorthMeters = evictedHistory.creationDomainShiftRemainderNorthMeters;

    // Path B rebuilds fresh from creationAnchor; mark all persistent sites Absent so modifications
    // applied in-line during replay mark themselves materialized (preserving bit-exact Path B) while
    // re-entering sites after > D3 detours composite cleanly at their exact replay shift (#113).
    for (auto& site : persistence.persistentModifiedSites) {
        site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
        site.materializedModificationCountPerDomain.fill(0U);
    }
    queueOrCompleteSurfaceReplay(
        resources,
        persistence,
        worldState,
        evictedHistory.creationAnchor,
        evictedHistory.creationEventIndex,
        executedStepCount,
        evictedHistory.appliedShifts,
        true,
        evictedHistory.appliedModifications,
        0U
    );
    if (!persistence.replayState.isActive) {
        advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
    }
    return true;
}

} // namespace derivean::render::simulation
