#include "surface/cache/fn/BeginDepartingSurfaceRegionCapture.hpp"
#include "surface/cache/fn/CaptureDepartingSurfaceRegion.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "surface/fn/ComputeGreatCircleDistance.hpp"
#include "replay/fn/VisitedSurfaceRegions.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include <algorithm>
#include <cstdio>

namespace derivean::render::simulation {

namespace {

constexpr std::size_t kMaximumCachedSurfaceRegions = 4U;

} // namespace

bool beginAsyncDepartingRegionCacheCapture(
    const GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& departingAnchor,
    const engine::voxel::SurfaceAnchor& protectedTargetAnchor,
    std::uint64_t executedStepCount
) {
    advancePendingAsyncSurfaceCacheCapture(resources, persistence, true);

    const double planetRadius = worldState.planetConfiguration.planetRadiusMeters;
    persistence.activeRegionHistory.currentAnchor = departingAnchor;
    upsertVisitedRegionHistory(persistence, persistence.activeRegionHistory, planetRadius);

    SDL_GPUFence* downloadFence = submitAsyncActiveSurfaceAndLedgerDownload(resources);
    if (downloadFence == nullptr) {
        return false;
    }

    // Reuse (1) the departing region's existing valid slot, (2) any previously invalidated warm slot,
    // or (3) the oldest evictable valid slot IN PLACE so cache evictions never VirtualAlloc/VirtualFree
    // full-region vectors on the transition frame (#111).
    std::size_t targetSlotIndex = persistence.surfaceRegionCache.size();
    bool isAppendedSlot = false;
    for (std::size_t slotIndex = 0U; slotIndex < persistence.surfaceRegionCache.size(); ++slotIndex) {
        const CachedSurfaceRegion& entry = persistence.surfaceRegionCache[slotIndex];
        if (entry.hasValidSnapshot &&
            !entry.isAsyncCaptureInProgress &&
            computeGreatCircleDistanceMeters(
                entry.surfaceAnchor.anchorDirection,
                departingAnchor.anchorDirection,
                planetRadius
            ) < 1.0) {
            targetSlotIndex = slotIndex;
            break;
        }
    }

    if (targetSlotIndex == persistence.surfaceRegionCache.size()) {
        for (std::size_t slotIndex = 0U; slotIndex < persistence.surfaceRegionCache.size(); ++slotIndex) {
            const CachedSurfaceRegion& entry = persistence.surfaceRegionCache[slotIndex];
            if (!entry.hasValidSnapshot && !entry.isAsyncCaptureInProgress) {
                targetSlotIndex = slotIndex;
                break;
            }
        }
    }

    if (targetSlotIndex == persistence.surfaceRegionCache.size()) {
        if (persistence.surfaceRegionCache.size() < kMaximumCachedSurfaceRegions) {
            persistence.surfaceRegionCache.emplace_back();
            persistence.surfaceRegionCache.back().hasValidSnapshot = false;
            targetSlotIndex = persistence.surfaceRegionCache.size() - 1U;
            isAppendedSlot = true;
        } else {
            std::size_t oldestEvictableIndex = persistence.surfaceRegionCache.size();
            for (std::size_t slotIndex = 0U; slotIndex < persistence.surfaceRegionCache.size(); ++slotIndex) {
                const CachedSurfaceRegion& entry = persistence.surfaceRegionCache[slotIndex];
                const bool isProtectedTarget =
                    entry.hasValidSnapshot &&
                    !entry.isAsyncCaptureInProgress &&
                    computeGreatCircleDistanceMeters(
                        entry.surfaceAnchor.anchorDirection,
                        protectedTargetAnchor.anchorDirection,
                        planetRadius
                    ) < 1.0;
                if (isProtectedTarget) {
                    continue;
                }
                if (oldestEvictableIndex == persistence.surfaceRegionCache.size() ||
                    entry.lastUsedSequenceNumber <
                        persistence.surfaceRegionCache[oldestEvictableIndex].lastUsedSequenceNumber) {
                    oldestEvictableIndex = slotIndex;
                }
            }
            if (oldestEvictableIndex < persistence.surfaceRegionCache.size()) {
                targetSlotIndex = oldestEvictableIndex;
            } else {
                persistence.surfaceRegionCache.emplace_back();
                persistence.surfaceRegionCache.back().hasValidSnapshot = false;
                targetSlotIndex = persistence.surfaceRegionCache.size() - 1U;
                isAppendedSlot = true;
            }
        }
    }

    const auto departureClock = engine::world::readWorldSimulationClock(worldState);
    std::vector<std::array<std::uint8_t, engine::gpu::gpuSurfaceDomainCount>> departingSiteMaterializationStates;
    std::vector<std::array<std::size_t, engine::gpu::gpuSurfaceDomainCount>> departingSiteMaterializedModificationCounts;
    departingSiteMaterializationStates.reserve(persistence.persistentModifiedSites.size());
    departingSiteMaterializedModificationCounts.reserve(persistence.persistentModifiedSites.size());
    for (const auto& site : persistence.persistentModifiedSites) {
        departingSiteMaterializationStates.push_back(site.domainMaterializationState);
        departingSiteMaterializedModificationCounts.push_back(site.materializedModificationCountPerDomain);
    }
    persistence.surfaceRegionCache[targetSlotIndex].isAsyncCaptureInProgress = true;
    persistence.pendingAsyncCacheCapture = PendingAsyncSurfaceCacheCapture{
        true,
        false,
        false,
        isAppendedSlot,
        false,
        downloadFence,
        targetSlotIndex,
        0U,
        planetRadius,
        departingAnchor,
        executedStepCount,
        derivean::simulation::time::toTotalSeconds(departureClock),
        ++persistence.cacheAccessSequenceCounter,
        persistence.activeRegionHistory.appliedShifts.size(),
        persistence.nextLocalModificationIdentifier,
        std::move(departingSiteMaterializationStates),
        std::move(departingSiteMaterializedModificationCounts),
        resources.domainShiftRemainderEastMeters,
        resources.domainShiftRemainderNorthMeters,
        {},
        {},
        departureClock,
    };
    return true;
}

} // namespace derivean::render::simulation
