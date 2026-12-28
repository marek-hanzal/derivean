// Cohesive single-owner LRU cache service (278 lines): owns thread-safe brick storage, selective live-overlay
// revision eviction, and footprint-batched parallel Dual Contouring brick builds.
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlayFootprints.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <map>
#include <tuple>
#include <unordered_set>
#include <utility>

namespace derivean::engine::surfaceVolumetricTerrain {
namespace {

struct HorizontalFootprintBatch {
    std::int32_t originEastMeters = 0;
    std::int32_t originSouthMeters = 0;
    std::uint32_t brickEdgeMeters = 0U;
    std::vector<std::size_t> outputIndices;
};

} // namespace

VolumetricTerrainBrickCache::VolumetricTerrainBrickCache(std::size_t maximumResidentBricks)
    : maximumResidentBricks_(std::max<std::size_t>(maximumResidentBricks, 1U)) {
    indexMap_.reserve(maximumResidentBricks_);
}

void VolumetricTerrainBrickCache::invalidate() noexcept {
    const std::lock_guard lock{mutex_};
    indexMap_.clear();
    recencyList_.clear();
    activeFrame_.initialized = false;
    ++generationCounter_;
}

std::size_t VolumetricTerrainBrickCache::residentBrickCount() const noexcept {
    const std::lock_guard lock{mutex_};
    return indexMap_.size();
}

std::size_t VolumetricTerrainBrickCache::capacity() const noexcept {
    return maximumResidentBricks_;
}

std::uint64_t VolumetricTerrainBrickCache::synchronizeFrameLocked(
    const VolumetricTerrainCacheRevision& cacheRevision, const surfaceExplorer::SurfaceExplorer& explorer,
    double radiusMeters, const surfaceExplorer::SurfaceRelief* liveRelief,
    std::vector<VolumetricTerrainBrickKey>* evictedKeysOut, bool* fullCacheClearedOut) {
    if (fullCacheClearedOut != nullptr) {
        *fullCacheClearedOut = false;
    }
    if (activeFrame_.matches(cacheRevision, explorer, radiusMeters)) {
        return generationCounter_;
    }

    const bool baseOrFrameChanged = !activeFrame_.initialized ||
                                    !activeFrame_.revision.matchesBasePlanetaryRevision(cacheRevision) ||
                                    activeFrame_.chartUp != explorer.up || activeFrame_.chartEast != explorer.east ||
                                    activeFrame_.radiusMeters != radiusMeters || liveRelief == nullptr;
    if (baseOrFrameChanged) {
        indexMap_.clear();
        recencyList_.clear();
        activeFrame_ = FrameSignature{
            .revision = cacheRevision,
            .chartUp = explorer.up,
            .chartEast = explorer.east,
            .radiusMeters = radiusMeters,
            .initialized = true,
        };
        ++generationCounter_;
        if (fullCacheClearedOut != nullptr) {
            *fullCacheClearedOut = true;
        }
        return generationCounter_;
    }

    const unsigned int changedOverlayBits =
        detail::computeChangedVolumetricLiveOverlayBits(activeFrame_.revision, cacheRevision);

    bool anyEvicted = false;
    for (auto iterator = recencyList_.begin(); iterator != recencyList_.end();) {
        const unsigned int currentOverlapMask = static_cast<unsigned int>(detail::computeBrickLiveOverlayMask(
            liveRelief, explorer, radiusMeters, iterator->key, iterator->hasPlanetaryConsolidatedSeaIce));
        const unsigned int combinedOverlayMask =
            static_cast<unsigned int>(iterator->liveOverlayMask) | currentOverlapMask;
        if ((combinedOverlayMask & changedOverlayBits) != 0U) {
            if (evictedKeysOut != nullptr) {
                evictedKeysOut->push_back(iterator->key);
            }
            indexMap_.erase(iterator->key);
            iterator = recencyList_.erase(iterator);
            anyEvicted = true;
        } else {
            ++iterator;
        }
    }
    activeFrame_.revision = cacheRevision;
    if (anyEvicted) {
        ++generationCounter_;
    }
    return generationCounter_;
}

void VolumetricTerrainBrickCache::storeBrickLocked(const VolumetricTerrainBrickKey& brickKey,
                                                   std::shared_ptr<const VolumetricTerrainBrickMesh> brickMesh,
                                                   std::uint8_t liveOverlayMask, bool hasPlanetaryConsolidatedSeaIce) {
    if (const auto iterator = indexMap_.find(brickKey); iterator != indexMap_.end()) {
        iterator->second->mesh = std::move(brickMesh);
        iterator->second->liveOverlayMask = liveOverlayMask;
        iterator->second->hasPlanetaryConsolidatedSeaIce = hasPlanetaryConsolidatedSeaIce;
        recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
        return;
    }
    while (indexMap_.size() >= maximumResidentBricks_ && !recencyList_.empty()) {
        indexMap_.erase(recencyList_.back().key);
        recencyList_.pop_back();
    }
    recencyList_.push_front(CacheSlot{.key = brickKey,
                                      .mesh = std::move(brickMesh),
                                      .liveOverlayMask = liveOverlayMask,
                                      .hasPlanetaryConsolidatedSeaIce = hasPlanetaryConsolidatedSeaIce});
    indexMap_.emplace(brickKey, recencyList_.begin());
}

std::vector<VolumetricTerrainBrickKey> VolumetricTerrainBrickCache::synchronizeRevision(
    const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const VolumetricTerrainCacheRevision& cacheRevision, const surfaceExplorer::SurfaceRelief* liveRelief,
    bool* fullCacheClearedOut) {
    std::vector<VolumetricTerrainBrickKey> evictedKeys;
    const std::lock_guard lock{mutex_};
    static_cast<void>(
        synchronizeFrameLocked(cacheRevision, explorer, radiusMeters, liveRelief, &evictedKeys, fullCacheClearedOut));
    return evictedKeys;
}

std::shared_ptr<const VolumetricTerrainBrickMesh> VolumetricTerrainBrickCache::findResidentBrick(
    const VolumetricTerrainBrickKey& brickKey) const {
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(brickKey);
    return iterator != indexMap_.end() ? iterator->second->mesh : nullptr;
}

std::shared_ptr<const VolumetricTerrainBrickMesh> VolumetricTerrainBrickCache::acquireBrickSynchronously(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const VolumetricTerrainCacheRevision& cacheRevision, const VolumetricTerrainBrickKey& brickKey,
    const surfaceExplorer::SurfaceRelief* liveRelief) {
    std::uint64_t observedGeneration = 0U;
    {
        const std::lock_guard lock{mutex_};
        observedGeneration = synchronizeFrameLocked(cacheRevision, explorer, radiusMeters, liveRelief);
        if (const auto iterator = indexMap_.find(brickKey); iterator != indexMap_.end()) {
            recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
            return iterator->second->mesh;
        }
    }

    const VolumetricTerrainColumnGrid columnGrid =
        sampleVolumetricTerrainColumnGrid(explorer, planetary, radiusMeters, brickKey.originEastMeters,
                                          brickKey.originSouthMeters, brickKey.brickEdgeMeters, liveRelief);
    auto builtBrick =
        std::make_shared<VolumetricTerrainBrickMesh>(buildVolumetricTerrainBrickMesh(columnGrid, brickKey));
    const std::uint8_t overlayMask = detail::computeBrickLiveOverlayMask(liveRelief, explorer, radiusMeters, brickKey,
                                                                         columnGrid.hasPlanetaryConsolidatedSeaIce);
    {
        const std::lock_guard lock{mutex_};
        if (generationCounter_ == observedGeneration) {
            storeBrickLocked(brickKey, builtBrick, overlayMask, columnGrid.hasPlanetaryConsolidatedSeaIce);
        }
    }
    return builtBrick;
}

std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>> VolumetricTerrainBrickCache::requestVisibleBricks(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const VolumetricTerrainCacheRevision& revision,
    std::span<const VolumetricTerrainBrickKey> requestedKeys, core::WorkQueue* workQueue,
    std::uint32_t maximumBuildsPerCall, std::size_t* remainingUnbuiltCountOut,
    const surfaceExplorer::SurfaceRelief* liveRelief) {
    std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>> visibleBricks;
    visibleBricks.reserve(requestedKeys.size());
    std::vector<VolumetricTerrainBrickKey> bricksToBuild;
    bricksToBuild.reserve(maximumBuildsPerCall);

    std::unordered_set<VolumetricTerrainBrickKey, VolumetricTerrainBrickKeyHash> deduplicatedKeys;
    deduplicatedKeys.reserve(requestedKeys.size());
    std::uint64_t observedGeneration = 0U;
    std::size_t missingCount = 0U;
    {
        const std::lock_guard lock{mutex_};
        observedGeneration = synchronizeFrameLocked(revision, explorer, radiusMeters, liveRelief);
        for (const VolumetricTerrainBrickKey& brickKey : requestedKeys) {
            if (!deduplicatedKeys.insert(brickKey).second) {
                continue;
            }
            if (const auto iterator = indexMap_.find(brickKey); iterator != indexMap_.end()) {
                recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
                if (iterator->second->mesh && iterator->second->mesh->valid && !iterator->second->mesh->empty) {
                    visibleBricks.push_back(iterator->second->mesh);
                }
                continue;
            }
            ++missingCount;
            if (bricksToBuild.size() < static_cast<std::size_t>(maximumBuildsPerCall)) {
                bricksToBuild.push_back(brickKey);
            }
        }
    }

    if (!bricksToBuild.empty()) {
        // Group stacked vertical bricks sharing one horizontal footprint so the 19x19 column grid is sampled once.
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

        std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>> builtBricks(bricksToBuild.size());
        std::vector<std::uint8_t> builtOverlayMasks(bricksToBuild.size(), 0U);
        std::vector<std::uint8_t> builtHasConsolidatedSeaIce(bricksToBuild.size(), 0U);
        const auto bakeFootprintBatch = [&](std::size_t batchIndex) {
            const HorizontalFootprintBatch& batch = batches[batchIndex];
            const VolumetricTerrainColumnGrid columnGrid =
                sampleVolumetricTerrainColumnGrid(explorer, planetary, radiusMeters, batch.originEastMeters,
                                                  batch.originSouthMeters, batch.brickEdgeMeters, liveRelief);
            const std::uint8_t footprintOverlayMask = detail::computeBrickLiveOverlayMask(
                liveRelief, explorer, radiusMeters, bricksToBuild[batch.outputIndices.front()],
                columnGrid.hasPlanetaryConsolidatedSeaIce);
            const std::uint8_t footprintHasSeaIceFlag = columnGrid.hasPlanetaryConsolidatedSeaIce ? 1U : 0U;
            for (const std::size_t outputSlot : batch.outputIndices) {
                builtBricks[outputSlot] = std::make_shared<VolumetricTerrainBrickMesh>(
                    buildVolumetricTerrainBrickMesh(columnGrid, bricksToBuild[outputSlot]));
                builtOverlayMasks[outputSlot] = footprintOverlayMask;
                builtHasConsolidatedSeaIce[outputSlot] = footprintHasSeaIceFlag;
            }
        };
        if (workQueue != nullptr && batches.size() >= 2U) {
            workQueue->runBatch(batches.size(), bakeFootprintBatch);
        } else {
            for (std::size_t batchIndex = 0U; batchIndex < batches.size(); ++batchIndex) {
                bakeFootprintBatch(batchIndex);
            }
        }

        const std::lock_guard lock{mutex_};
        if (generationCounter_ == observedGeneration) {
            for (std::size_t buildIndex = 0U; buildIndex < bricksToBuild.size(); ++buildIndex) {
                storeBrickLocked(bricksToBuild[buildIndex], builtBricks[buildIndex], builtOverlayMasks[buildIndex],
                                 builtHasConsolidatedSeaIce[buildIndex] != 0U);
                if (builtBricks[buildIndex] && builtBricks[buildIndex]->valid && !builtBricks[buildIndex]->empty) {
                    visibleBricks.push_back(builtBricks[buildIndex]);
                }
            }
        }
    }

    if (remainingUnbuiltCountOut != nullptr) {
        const std::size_t remaining = missingCount > bricksToBuild.size() ? (missingCount - bricksToBuild.size()) : 0U;
        *remainingUnbuiltCountOut = remaining;
    }
    return visibleBricks;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
