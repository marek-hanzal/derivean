#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlayFootprints.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainChunkPlanEntry.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <span>
#include <unordered_map>
#include <unordered_set>

namespace derivean::render::world {

using VolumetricChunkPlanCacheMap =
    std::unordered_map<SurfaceChunkBoundsKey, VolumetricTerrainChunkPlanEntry, SurfaceChunkBoundsKeyHash>;

// Computes the conservative live-overlay footprint mask for one static chunk bounds key using the same 1-voxel pad
// used during vertical slab envelope planning.
[[nodiscard]] inline std::uint8_t computeChunkPlanLiveOverlayMask(
    const SurfaceChunkBoundsKey& boundsKey, bool footprintHasSeaIce,
    const engine::surfaceExplorer::SurfaceRelief& relief, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters) noexcept {
    const double edgeDouble = static_cast<double>(boundsKey.edgeMeters);
    const double voxelSpacingMeters =
        edgeDouble / static_cast<double>(engine::surfaceVolumetricTerrain::volumetricBrickCellsPerSide);
    const glm::dvec2 minimumChart{static_cast<double>(boundsKey.westMeters) - voxelSpacingMeters,
                                  static_cast<double>(boundsKey.northMeters) - voxelSpacingMeters};
    const glm::dvec2 maximumChart{static_cast<double>(boundsKey.westMeters) + edgeDouble + voxelSpacingMeters,
                                  static_cast<double>(boundsKey.northMeters) + edgeDouble + voxelSpacingMeters};
    return engine::surfaceVolumetricTerrain::detail::encodeVolumetricLiveOverlayMask(
        engine::surfaceVolumetricTerrain::detail::detectVolumetricLiveOverlayFootprintOverlap(
            &relief, explorer, planetRadiusMeters, minimumChart, maximumChart, footprintHasSeaIce));
}

// Selectively erases cached chunk plan entries whose recorded or current live-overlay footprint overlaps any changed
// overlay revision bit (or an evicted brick), preserving unaffected distant chunks outside the changed overlay.
inline void invalidateVolumetricChunkPlanCacheForOverlayRevisionChange(
    VolumetricChunkPlanCacheMap& chunkPlanCacheInOut,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainCacheRevision& previousRevision,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainCacheRevision& nextRevision,
    std::span<const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey> evictedBrickKeys,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters) {
    const unsigned int changedOverlayBits =
        engine::surfaceVolumetricTerrain::detail::computeChangedVolumetricLiveOverlayBits(previousRevision,
                                                                                          nextRevision);
    if (changedOverlayBits == 0U && evictedBrickKeys.empty()) {
        return;
    }
    std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash> evictedChunkBounds;
    evictedChunkBounds.reserve(evictedBrickKeys.size() * 2U + 1U);
    for (const auto& evictedKey : evictedBrickKeys) {
        evictedChunkBounds.insert(SurfaceChunkBoundsKey{
            .westMeters = evictedKey.originEastMeters,
            .northMeters = evictedKey.originSouthMeters,
            .edgeMeters = static_cast<std::int32_t>(evictedKey.brickEdgeMeters),
        });
    }
    const unsigned int nonStratifiedChangedBits =
        changedOverlayBits &
        ~static_cast<unsigned int>(engine::surfaceVolumetricTerrain::detail::liveOverlayBitStratifiedContinuum);
    const bool stratifiedContinuumChanged =
        (changedOverlayBits &
         static_cast<unsigned int>(engine::surfaceVolumetricTerrain::detail::liveOverlayBitStratifiedContinuum)) != 0U;

    std::erase_if(chunkPlanCacheInOut, [&](const auto& cacheEntry) noexcept {
        if (evictedChunkBounds.contains(cacheEntry.first)) {
            return true;
        }
        const bool footprintHasSeaIce =
            cacheEntry.second.hasConsolidatedSeaIce || cacheEntry.second.hasPlanetaryConsolidatedSeaIce;
        const unsigned int currentOverlayMask = static_cast<unsigned int>(computeChunkPlanLiveOverlayMask(
            cacheEntry.first, footprintHasSeaIce, relief, explorer, planetRadiusMeters));
        const unsigned int combinedOverlayMask =
            static_cast<unsigned int>(cacheEntry.second.liveOverlayMask) | currentOverlayMask;
        if ((combinedOverlayMask & nonStratifiedChangedBits) != 0U) {
            return true;
        }
        if (stratifiedContinuumChanged &&
            (combinedOverlayMask &
             static_cast<unsigned int>(engine::surfaceVolumetricTerrain::detail::liveOverlayBitStratifiedContinuum)) !=
                0U) {
            if (!relief.stratifiedContinuumCache) {
                return true;
            }
            const double edgeDouble = static_cast<double>(cacheEntry.first.edgeMeters);
            const double voxelSpacingMeters =
                edgeDouble / static_cast<double>(engine::surfaceVolumetricTerrain::volumetricBrickCellsPerSide);
            return relief.stratifiedContinuumCache->hasLocalizedDirtyMutationOverlap(
                previousRevision.stratifiedContinuumRevision, explorer.east, explorer.up, explorer.south,
                planetRadiusMeters,
                {static_cast<double>(cacheEntry.first.westMeters) - voxelSpacingMeters,
                 static_cast<double>(cacheEntry.first.northMeters) - voxelSpacingMeters},
                {static_cast<double>(cacheEntry.first.westMeters) + edgeDouble + voxelSpacingMeters,
                 static_cast<double>(cacheEntry.first.northMeters) + edgeDouble + voxelSpacingMeters},
                -1.0e9, 1.0e9);
        }
        return false;
    });
}

} // namespace derivean::render::world
