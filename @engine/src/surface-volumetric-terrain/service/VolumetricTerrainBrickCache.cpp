#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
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

std::uint64_t VolumetricTerrainBrickCache::synchronizeFrameLocked(const VolumetricTerrainCacheRevision& cacheRevision,
                                                                  const surfaceExplorer::SurfaceExplorer& explorer,
                                                                  double radiusMeters) noexcept {
    if (!activeFrame_.matches(cacheRevision, explorer, radiusMeters)) {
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
    }
    return generationCounter_;
}

void VolumetricTerrainBrickCache::storeBrickLocked(const VolumetricTerrainBrickKey& brickKey,
                                                   std::shared_ptr<const VolumetricTerrainBrickMesh> brickMesh) {
    if (const auto iterator = indexMap_.find(brickKey); iterator != indexMap_.end()) {
        iterator->second->mesh = std::move(brickMesh);
        recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
        return;
    }
    while (indexMap_.size() >= maximumResidentBricks_ && !recencyList_.empty()) {
        indexMap_.erase(recencyList_.back().key);
        recencyList_.pop_back();
    }
    recencyList_.push_front(CacheSlot{.key = brickKey, .mesh = std::move(brickMesh)});
    indexMap_.emplace(brickKey, recencyList_.begin());
}

std::shared_ptr<const VolumetricTerrainBrickMesh> VolumetricTerrainBrickCache::findResidentBrick(
    const VolumetricTerrainBrickKey& brickKey) const {
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(brickKey);
    return iterator != indexMap_.end() ? iterator->second->mesh : nullptr;
}

std::shared_ptr<const VolumetricTerrainBrickMesh> VolumetricTerrainBrickCache::acquireBrickSynchronously(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 observerChartMeters, const VolumetricTerrainCacheRevision& cacheRevision,
    const VolumetricTerrainBrickKey& brickKey) {
    std::uint64_t observedGeneration = 0U;
    {
        const std::lock_guard lock{mutex_};
        observedGeneration = synchronizeFrameLocked(cacheRevision, explorer, radiusMeters);
        if (const auto iterator = indexMap_.find(brickKey); iterator != indexMap_.end()) {
            recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
            return iterator->second->mesh;
        }
    }

    auto builtBrick = std::make_shared<VolumetricTerrainBrickMesh>(
        buildVolumetricTerrainBrickMesh(explorer, planetary, radiusMeters, observerChartMeters, brickKey));
    {
        const std::lock_guard lock{mutex_};
        if (generationCounter_ == observedGeneration) {
            storeBrickLocked(brickKey, builtBrick);
        }
    }
    return builtBrick;
}

std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>> VolumetricTerrainBrickCache::requestVisibleBricks(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 observerChartMeters, const VolumetricTerrainCacheRevision& cacheRevision,
    std::span<const VolumetricTerrainBrickKey> requestedBricks, core::WorkQueue* workerQueue,
    std::uint32_t maximumNewBuildsThisFrame, std::size_t* remainingUnbuiltCountOut) {
    std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>> visibleBricks;
    visibleBricks.reserve(requestedBricks.size());
    std::vector<VolumetricTerrainBrickKey> bricksToBuild;
    bricksToBuild.reserve(maximumNewBuildsThisFrame);

    std::unordered_set<VolumetricTerrainBrickKey, VolumetricTerrainBrickKeyHash> deduplicatedKeys;
    deduplicatedKeys.reserve(requestedBricks.size());
    std::uint64_t observedGeneration = 0U;
    std::size_t missingCount = 0U;
    {
        const std::lock_guard lock{mutex_};
        observedGeneration = synchronizeFrameLocked(cacheRevision, explorer, radiusMeters);
        for (const VolumetricTerrainBrickKey& brickKey : requestedBricks) {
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
            if (bricksToBuild.size() < static_cast<std::size_t>(maximumNewBuildsThisFrame)) {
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
        const auto bakeFootprintBatch = [&](std::size_t batchIndex) {
            const HorizontalFootprintBatch& batch = batches[batchIndex];
            const VolumetricTerrainColumnGrid columnGrid =
                sampleVolumetricTerrainColumnGrid(explorer, planetary, radiusMeters, batch.originEastMeters,
                                                  batch.originSouthMeters, batch.brickEdgeMeters, observerChartMeters);
            for (const std::size_t outputSlot : batch.outputIndices) {
                builtBricks[outputSlot] = std::make_shared<VolumetricTerrainBrickMesh>(
                    buildVolumetricTerrainBrickMesh(columnGrid, bricksToBuild[outputSlot]));
            }
        };
        if (workerQueue != nullptr && batches.size() >= 2U) {
            workerQueue->runBatch(batches.size(), bakeFootprintBatch);
        } else {
            for (std::size_t batchIndex = 0U; batchIndex < batches.size(); ++batchIndex) {
                bakeFootprintBatch(batchIndex);
            }
        }

        const std::lock_guard lock{mutex_};
        if (generationCounter_ == observedGeneration) {
            for (std::size_t buildIndex = 0U; buildIndex < bricksToBuild.size(); ++buildIndex) {
                storeBrickLocked(bricksToBuild[buildIndex], builtBricks[buildIndex]);
                if (builtBricks[buildIndex] && builtBricks[buildIndex]->valid && !builtBricks[buildIndex]->empty) {
                    visibleBricks.push_back(builtBricks[buildIndex]);
                }
            }
        }
    }

    if (remainingUnbuiltCountOut != nullptr) {
        *remainingUnbuiltCountOut = missingCount > bricksToBuild.size() ? (missingCount - bricksToBuild.size()) : 0U;
    }
    return visibleBricks;
}

} // namespace derivean::engine::surfaceVolumetricTerrain
