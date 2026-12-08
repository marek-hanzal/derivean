#include "surface/landing/fn/RestoreCachedSurfaceRegion.hpp"
#include "replay/fn/VisitedSurfaceRegions.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include <cstdio>
#include <utility>

namespace derivean::render::simulation {

bool restoreCachedSurfaceRegion(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState,
    CachedSurfaceRegion& cachedTarget,
    const engine::voxel::SurfaceAnchor& targetAnchor,
    double planetRadius,
    std::uint64_t executedStepCount
) {
    if (!uploadActiveSurfaceAndLedger(
            resources,
            cachedTarget.surfaceCellStates,
            cachedTarget.boundaryLedger,
            cachedTarget.interiorColumn,
            false
        )) {
        std::fprintf(
            stderr,
            "[render] Path A surface cache upload failed; preserving departing surface and pending transition.\n"
        );
        return false;
    }
    persistence.replayState = PendingSurfaceReplayState{};
    cachedTarget.lastUsedSequenceNumber = ++persistence.cacheAccessSequenceCounter;
    worldState.surfaceAnchor = cachedTarget.surfaceAnchor;
    worldState.surfaceAnchorGeneration += 1ULL;
    worldState.pendingCrosshairTeleport = false;
    worldState.pendingGpuShiftEastMeters = 0.0;
    worldState.pendingGpuShiftNorthMeters = 0.0;
    resources.domainShiftRemainderEastMeters = cachedTarget.domainShiftRemainderEastMeters;
    resources.domainShiftRemainderNorthMeters = cachedTarget.domainShiftRemainderNorthMeters;

    if (const VisitedSurfaceRegionHistory* targetHistory =
            findVisitedRegionHistory(persistence, targetAnchor, planetRadius)) {
        persistence.activeRegionHistory = *targetHistory;
    } else {
        persistence.activeRegionHistory.currentAnchor = cachedTarget.surfaceAnchor;
    }
    // Restore exact materialization state baked into this cache snapshot so already-present sites
    // skip redundant compositing (preserving bit-exact Path A & boundary ledger) while external sites
    // created after capture remain Absent and composite cleanly (#113).
    for (std::size_t siteIndex = 0U; siteIndex < persistence.persistentModifiedSites.size(); ++siteIndex) {
        auto& site = persistence.persistentModifiedSites[siteIndex];
        if (siteIndex < cachedTarget.savedSiteMaterializationStates.size() &&
            site.latestModificationIdentifier <= cachedTarget.savedMaximumModificationIdentifier) {
            site.domainMaterializationState = cachedTarget.savedSiteMaterializationStates[siteIndex];
            if (siteIndex < cachedTarget.savedSiteMaterializedModificationCounts.size()) {
                site.materializedModificationCountPerDomain =
                    cachedTarget.savedSiteMaterializedModificationCounts[siteIndex];
            } else {
                site.materializedModificationCountPerDomain.fill(site.modifications.size());
            }
        } else {
            site.domainMaterializationState.fill(PersistentModifiedSurfaceSite::kDomainAbsent);
            site.materializedModificationCountPerDomain.fill(0U);
        }
    }
    std::vector<engine::voxel::SurfaceLocalModification> postCacheModifications;
    for (const auto& modification : persistence.activeRegionHistory.appliedModifications) {
        if (modification.modificationIdentifier > cachedTarget.savedMaximumModificationIdentifier) {
            postCacheModifications.push_back(modification);
        }
    }
    queueOrCompleteSurfaceReplay(
        resources,
        persistence,
        worldState,
        cachedTarget.surfaceAnchor,
        cachedTarget.savedCompletedStepCount,
        executedStepCount,
        {},
        false,
        std::move(postCacheModifications),
        cachedTarget.savedShiftCount
    );
    if (!persistence.replayState.isActive) {
        advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);
    }
    return true;
}

} // namespace derivean::render::simulation
