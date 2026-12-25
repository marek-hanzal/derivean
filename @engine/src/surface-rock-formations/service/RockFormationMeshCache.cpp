#include "surface-rock-formations/service/RockFormationMeshCache.hpp"

#include "surface-rock-formations/fn/BuildRockFormationTileMesh.hpp"

#include <algorithm>
#include <unordered_set>
#include <utility>

namespace derivean::engine::surfaceRockFormations {

RockFormationMeshCache::RockFormationMeshCache(std::size_t maximumResidentTiles)
    : maximumResidentTiles_(std::max<std::size_t>(maximumResidentTiles, 1U)) {
    keyLookup_.reserve(maximumResidentTiles_);
}

void RockFormationMeshCache::invalidate() noexcept {
    const std::lock_guard lock{mutex_};
    keyLookup_.clear();
    leastRecentlyUsedEntries_.clear();
    frameIdentity_.initialized = false;
    ++frameGeneration_;
}

std::size_t RockFormationMeshCache::residentTileCount() const noexcept {
    const std::lock_guard lock{mutex_};
    return keyLookup_.size();
}

std::size_t RockFormationMeshCache::capacity() const noexcept {
    return maximumResidentTiles_;
}

std::uint64_t RockFormationMeshCache::ensureChartFrameLocked(std::uint64_t planetRevision,
                                                             const surfaceExplorer::SurfaceExplorer& explorer,
                                                             double radiusMeters) noexcept {
    if (!frameIdentity_.matches(planetRevision, explorer, radiusMeters)) {
        keyLookup_.clear();
        leastRecentlyUsedEntries_.clear();
        frameIdentity_ = ChartFrameIdentity{
            .planetRevision = planetRevision,
            .chartUp = explorer.up,
            .chartEast = explorer.east,
            .radiusMeters = radiusMeters,
            .initialized = true,
        };
        ++frameGeneration_;
    }
    return frameGeneration_;
}

void RockFormationMeshCache::insertLocked(const RockFormationTileKey& tileKey,
                                          std::shared_ptr<const RockFormationTileMesh> mesh) {
    if (const auto iterator = keyLookup_.find(tileKey); iterator != keyLookup_.end()) {
        iterator->second->mesh = std::move(mesh);
        leastRecentlyUsedEntries_.splice(leastRecentlyUsedEntries_.begin(), leastRecentlyUsedEntries_,
                                         iterator->second);
        return;
    }
    while (keyLookup_.size() >= maximumResidentTiles_ && !leastRecentlyUsedEntries_.empty()) {
        keyLookup_.erase(leastRecentlyUsedEntries_.back().key);
        leastRecentlyUsedEntries_.pop_back();
    }
    leastRecentlyUsedEntries_.push_front(CacheEntry{.key = tileKey, .mesh = std::move(mesh)});
    keyLookup_.emplace(tileKey, leastRecentlyUsedEntries_.begin());
}

std::shared_ptr<const RockFormationTileMesh> RockFormationMeshCache::findResidentTile(
    const RockFormationTileKey& tileKey) const {
    const std::lock_guard lock{mutex_};
    const auto iterator = keyLookup_.find(tileKey);
    return iterator != keyLookup_.end() ? iterator->second->mesh : nullptr;
}

std::shared_ptr<const RockFormationTileMesh> RockFormationMeshCache::acquireTileSynchronously(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const RockFormationTileKey& tileKey) {
    std::uint64_t observedGeneration = 0U;
    {
        const std::lock_guard lock{mutex_};
        observedGeneration = ensureChartFrameLocked(tileKey.planetRevision, explorer, radiusMeters);
        if (const auto iterator = keyLookup_.find(tileKey); iterator != keyLookup_.end()) {
            leastRecentlyUsedEntries_.splice(leastRecentlyUsedEntries_.begin(), leastRecentlyUsedEntries_,
                                             iterator->second);
            return iterator->second->mesh;
        }
    }

    auto builtMesh =
        std::make_shared<RockFormationTileMesh>(buildRockFormationTileMesh(explorer, planetary, radiusMeters, tileKey));

    {
        const std::lock_guard lock{mutex_};
        if (frameGeneration_ == observedGeneration) {
            insertLocked(tileKey, builtMesh);
        }
    }
    return builtMesh;
}

std::vector<std::shared_ptr<const RockFormationTileMesh>> RockFormationMeshCache::requestVisibleTiles(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, std::uint64_t planetRevision, std::span<const RockFormationTileKey> requestedTiles,
    core::WorkQueue* workerQueue, std::uint32_t maximumNewBuildsThisFrame, std::size_t* remainingUnbuiltCountOut) {
    std::vector<std::shared_ptr<const RockFormationTileMesh>> visibleMeshes;
    visibleMeshes.reserve(requestedTiles.size());
    std::vector<RockFormationTileKey> tilesToBuild;
    tilesToBuild.reserve(maximumNewBuildsThisFrame);

    std::unordered_set<RockFormationTileKey, RockFormationTileKeyHash> seenRequestedKeys;
    seenRequestedKeys.reserve(requestedTiles.size());
    std::uint64_t observedGeneration = 0U;
    std::size_t totalMissingCount = 0U;
    {
        const std::lock_guard lock{mutex_};
        observedGeneration = ensureChartFrameLocked(planetRevision, explorer, radiusMeters);
        for (const RockFormationTileKey& rawKey : requestedTiles) {
            RockFormationTileKey normalizedKey = rawKey;
            normalizedKey.planetRevision = planetRevision;
            if (!seenRequestedKeys.insert(normalizedKey).second) {
                continue;
            }
            if (const auto iterator = keyLookup_.find(normalizedKey); iterator != keyLookup_.end()) {
                leastRecentlyUsedEntries_.splice(leastRecentlyUsedEntries_.begin(), leastRecentlyUsedEntries_,
                                                 iterator->second);
                if (iterator->second->mesh && iterator->second->mesh->hasGeometry()) {
                    visibleMeshes.push_back(iterator->second->mesh);
                }
                continue;
            }
            ++totalMissingCount;
            if (tilesToBuild.size() < static_cast<std::size_t>(maximumNewBuildsThisFrame)) {
                tilesToBuild.push_back(normalizedKey);
            }
        }
    }

    if (!tilesToBuild.empty()) {
        std::vector<std::shared_ptr<const RockFormationTileMesh>> builtMeshes(tilesToBuild.size());
        const auto buildSlot = [&](std::size_t slotIndex) {
            builtMeshes[slotIndex] = std::make_shared<RockFormationTileMesh>(
                buildRockFormationTileMesh(explorer, planetary, radiusMeters, tilesToBuild[slotIndex]));
        };
        if (workerQueue != nullptr && tilesToBuild.size() >= 2U) {
            workerQueue->runBatch(tilesToBuild.size(), buildSlot);
        } else {
            for (std::size_t slotIndex = 0U; slotIndex < tilesToBuild.size(); ++slotIndex) {
                buildSlot(slotIndex);
            }
        }

        const std::lock_guard lock{mutex_};
        if (frameGeneration_ == observedGeneration) {
            for (std::size_t slotIndex = 0U; slotIndex < tilesToBuild.size(); ++slotIndex) {
                insertLocked(tilesToBuild[slotIndex], builtMeshes[slotIndex]);
                if (builtMeshes[slotIndex] && builtMeshes[slotIndex]->hasGeometry()) {
                    visibleMeshes.push_back(builtMeshes[slotIndex]);
                }
            }
        }
    }

    if (remainingUnbuiltCountOut != nullptr) {
        *remainingUnbuiltCountOut =
            totalMissingCount > tilesToBuild.size() ? (totalMissingCount - tilesToBuild.size()) : 0U;
    }
    return visibleMeshes;
}

} // namespace derivean::engine::surfaceRockFormations
