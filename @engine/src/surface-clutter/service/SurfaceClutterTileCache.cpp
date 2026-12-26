#include "surface-clutter/service/SurfaceClutterTileCache.hpp"

#include "surface-clutter/fn/GenerateSurfaceClutterTile.hpp"

#include <algorithm>
#include <unordered_set>
#include <utility>

namespace derivean::engine::surfaceClutter {

SurfaceClutterTileCache::SurfaceClutterTileCache(std::size_t maximumResidentTiles)
    : maximumResidentTiles_(std::max<std::size_t>(maximumResidentTiles, 1U)) {
    entries_.reserve(maximumResidentTiles_);
}

void SurfaceClutterTileCache::invalidate() noexcept {
    entries_.clear();
    lruOrder_.clear();
}

bool SurfaceClutterTileCache::containsTile(const SurfaceClutterTileKey& key, std::uint64_t revision) const noexcept {
    const auto found = entries_.find(key);
    return found != entries_.end() && found->second.revision == revision;
}

void SurfaceClutterTileCache::evictExcessEntries() noexcept {
    while (entries_.size() > maximumResidentTiles_ && !lruOrder_.empty()) {
        const SurfaceClutterTileKey evictedKey = lruOrder_.back();
        lruOrder_.pop_back();
        entries_.erase(evictedKey);
    }
}

std::shared_ptr<const SurfaceClutterTileData> SurfaceClutterTileCache::acquireTileSynchronously(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const SurfaceClutterTileKey& key) {
    const std::uint64_t revision = planetary.sourceMatterRevision;
    if (const auto found = entries_.find(key);
        found != entries_.end() && found->second.revision == revision && found->second.tileData != nullptr) {
        lruOrder_.splice(lruOrder_.begin(), lruOrder_, found->second.lruIterator);
        return found->second.tileData;
    }

    auto generatedTile =
        std::make_shared<SurfaceClutterTileData>(generateSurfaceClutterTile(explorer, planetary, radiusMeters, key));
    if (const auto existing = entries_.find(key); existing != entries_.end()) {
        existing->second.revision = revision;
        existing->second.tileData = generatedTile;
        lruOrder_.splice(lruOrder_.begin(), lruOrder_, existing->second.lruIterator);
    } else {
        lruOrder_.push_front(key);
        entries_.emplace(key, Entry{
                                  .key = key,
                                  .revision = revision,
                                  .tileData = generatedTile,
                                  .lruIterator = lruOrder_.begin(),
                              });
        evictExcessEntries();
    }
    return generatedTile;
}

std::vector<std::shared_ptr<const SurfaceClutterTileData>> SurfaceClutterTileCache::requestVisibleTiles(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, std::uint64_t revision, std::span<const SurfaceClutterTileKey> requestedKeys,
    core::WorkQueue* workQueue, std::uint32_t maximumBuildsPerCall, std::size_t* remainingUnbuiltCountOut) {
    std::vector<std::shared_ptr<const SurfaceClutterTileData>> visibleTiles;
    visibleTiles.reserve(requestedKeys.size());

    std::vector<SurfaceClutterTileKey> pendingBuildKeys;
    pendingBuildKeys.reserve(maximumBuildsPerCall);

    std::unordered_set<SurfaceClutterTileKey, SurfaceClutterTileKeyHash> deduplicatedKeys;
    deduplicatedKeys.reserve(requestedKeys.size());

    std::size_t missingTileCount = 0U;
    for (const SurfaceClutterTileKey& key : requestedKeys) {
        if (!deduplicatedKeys.insert(key).second) {
            continue;
        }
        if (const auto found = entries_.find(key);
            found != entries_.end() && found->second.revision == revision && found->second.tileData != nullptr) {
            lruOrder_.splice(lruOrder_.begin(), lruOrder_, found->second.lruIterator);
            if (!found->second.tileData->empty()) {
                visibleTiles.push_back(found->second.tileData);
            }
            continue;
        }
        ++missingTileCount;
        if (pendingBuildKeys.size() < static_cast<std::size_t>(maximumBuildsPerCall)) {
            pendingBuildKeys.push_back(key);
        }
    }

    if (!pendingBuildKeys.empty()) {
        std::vector<std::shared_ptr<const SurfaceClutterTileData>> generatedTiles(pendingBuildKeys.size());
        const auto generateSlot = [&](std::size_t slotIndex) {
            generatedTiles[slotIndex] = std::make_shared<SurfaceClutterTileData>(
                generateSurfaceClutterTile(explorer, planetary, radiusMeters, pendingBuildKeys[slotIndex]));
        };
        if (workQueue != nullptr && pendingBuildKeys.size() >= 2U) {
            workQueue->runBatch(pendingBuildKeys.size(), generateSlot);
        } else {
            for (std::size_t slotIndex = 0U; slotIndex < pendingBuildKeys.size(); ++slotIndex) {
                generateSlot(slotIndex);
            }
        }

        for (std::size_t slotIndex = 0U; slotIndex < pendingBuildKeys.size(); ++slotIndex) {
            const SurfaceClutterTileKey& builtKey = pendingBuildKeys[slotIndex];
            const std::shared_ptr<const SurfaceClutterTileData>& builtData = generatedTiles[slotIndex];
            if (const auto existing = entries_.find(builtKey); existing != entries_.end()) {
                existing->second.revision = revision;
                existing->second.tileData = builtData;
                lruOrder_.splice(lruOrder_.begin(), lruOrder_, existing->second.lruIterator);
            } else {
                lruOrder_.push_front(builtKey);
                entries_.emplace(builtKey, Entry{
                                               .key = builtKey,
                                               .revision = revision,
                                               .tileData = builtData,
                                               .lruIterator = lruOrder_.begin(),
                                           });
            }
            if (builtData != nullptr && !builtData->empty()) {
                visibleTiles.push_back(builtData);
            }
        }
        evictExcessEntries();
    }

    if (remainingUnbuiltCountOut != nullptr) {
        *remainingUnbuiltCountOut =
            missingTileCount > pendingBuildKeys.size() ? (missingTileCount - pendingBuildKeys.size()) : 0U;
    }
    return visibleTiles;
}

} // namespace derivean::engine::surfaceClutter
