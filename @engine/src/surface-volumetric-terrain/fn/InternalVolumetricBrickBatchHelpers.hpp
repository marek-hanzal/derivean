#pragma once

#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStackGate.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlayFootprints.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <span>
#include <tuple>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct HorizontalFootprintBatch {
    std::int32_t originEastMeters = 0;
    std::int32_t originSouthMeters = 0;
    std::uint32_t brickEdgeMeters = 0U;
    std::vector<std::size_t> outputIndices;
};

struct BakedVolumetricBrickBatchResult {
    std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>> meshes;
    std::vector<std::uint8_t> overlayMasks;
    std::vector<std::uint8_t> hasConsolidatedSeaIceFlags;
};

[[nodiscard]] inline VolumetricTerrainCacheRevision ensureNearFieldStratifiedTileAndRefreshRevision(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief* liveRelief,
    double radiusMeters, const VolumetricTerrainCacheRevision& baseRevision, core::WorkQueue* workQueue) {
    VolumetricTerrainCacheRevision effectiveRevision = baseRevision;
    if (liveRelief == nullptr || !liveRelief->stratifiedContinuumCache) {
        return effectiveRevision;
    }
    const glm::dvec3 observerDirectionUnit = surfaceExplorer::surfaceGroundDirection(explorer, radiusMeters);
    if (isGeologicalVolumeStackActiveAtDirection(liveRelief, observerDirectionUnit, radiusMeters)) {
        return effectiveRevision;
    }
    if (stratifiedContinuum::ensureNearFieldStratifiedMatterVolumeTiles(liveRelief, observerDirectionUnit, radiusMeters,
                                                                        workQueue)) {
        effectiveRevision.stratifiedContinuumRevision = std::max(
            effectiveRevision.stratifiedContinuumRevision, liveRelief->stratifiedContinuumCache->mutationRevision());
    }
    return effectiveRevision;
}

[[nodiscard]] inline BakedVolumetricBrickBatchResult bakeVolumetricBrickFootprintBatches(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, std::span<const VolumetricTerrainBrickKey> bricksToBuild, core::WorkQueue* workQueue,
    const surfaceExplorer::SurfaceRelief* liveRelief, bool geometryOnlyForCollision = false) {
    std::map<std::tuple<std::int32_t, std::int32_t, std::uint32_t>, std::size_t> footprintToBatchIndex;
    std::vector<HorizontalFootprintBatch> batches;
    batches.reserve(bricksToBuild.size());
    for (std::size_t buildIndex = 0U; buildIndex < bricksToBuild.size(); ++buildIndex) {
        const VolumetricTerrainBrickKey& key = bricksToBuild[buildIndex];
        const auto footprintKey = std::tuple{key.originEastMeters, key.originSouthMeters, key.brickEdgeMeters};
        const auto [iterator, inserted] = footprintToBatchIndex.emplace(footprintKey, batches.size());
        if (inserted) {
            batches.push_back(HorizontalFootprintBatch{
                .originEastMeters = key.originEastMeters,
                .originSouthMeters = key.originSouthMeters,
                .brickEdgeMeters = key.brickEdgeMeters,
            });
        }
        batches[iterator->second].outputIndices.push_back(buildIndex);
    }

    BakedVolumetricBrickBatchResult result{};
    result.meshes.resize(bricksToBuild.size());
    result.overlayMasks.assign(bricksToBuild.size(), 0U);
    result.hasConsolidatedSeaIceFlags.assign(bricksToBuild.size(), 0U);
    const auto bakeFootprintBatch = [&](std::size_t batchIndex) {
        const HorizontalFootprintBatch& batch = batches[batchIndex];
        const VolumetricTerrainColumnGrid columnGrid =
            sampleVolumetricTerrainColumnGrid(explorer, planetary, radiusMeters, batch.originEastMeters,
                                              batch.originSouthMeters, batch.brickEdgeMeters, liveRelief);
        const std::uint8_t footprintOverlayMask =
            computeBrickLiveOverlayMask(liveRelief, explorer, radiusMeters, bricksToBuild[batch.outputIndices.front()],
                                        columnGrid.hasPlanetaryConsolidatedSeaIce);
        const std::uint8_t footprintHasSeaIceFlag = columnGrid.hasPlanetaryConsolidatedSeaIce ? 1U : 0U;
        for (const std::size_t outputSlot : batch.outputIndices) {
            result.meshes[outputSlot] = std::make_shared<VolumetricTerrainBrickMesh>(
                buildVolumetricTerrainBrickMesh(columnGrid, bricksToBuild[outputSlot], geometryOnlyForCollision));
            result.overlayMasks[outputSlot] = footprintOverlayMask;
            result.hasConsolidatedSeaIceFlags[outputSlot] = footprintHasSeaIceFlag;
        }
    };
    if (workQueue != nullptr && batches.size() >= 2U) {
        workQueue->runBatch(batches.size(), bakeFootprintBatch);
    } else {
        for (std::size_t batchIndex = 0U; batchIndex < batches.size(); ++batchIndex) {
            bakeFootprintBatch(batchIndex);
        }
    }
    return result;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
