#include "surface-clutter/service/SurfaceClutterTileCache.hpp"

#include "surface-clutter/fn/ComputeSurfaceClutterRevision.hpp"
#include "surface-clutter/fn/GenerateSurfaceClutterTile.hpp"

#include <algorithm>
#include <unordered_set>
#include <utility>

namespace derivean::engine::surfaceClutter {
namespace {

[[nodiscard]] SurfaceClutterTileKey normalizeSurfaceClutterTileKey(const SurfaceClutterTileKey& key) noexcept {
    SurfaceClutterTileKey normalized = key;
    normalized.tier = key.tier > 0U ? surfaceClutterMacroBoulderTier : surfaceClutterNearDetailTier;
    return normalized;
}

} // namespace

SurfaceClutterTileCache::SurfaceClutterTileCache(std::size_t maximumResidentTiles)
    : maximumResidentTiles_(std::max<std::size_t>(maximumResidentTiles, 1U)) {
    entries_.reserve(maximumResidentTiles_);
}

void SurfaceClutterTileCache::invalidate() noexcept {
    const std::lock_guard lock{mutex_};
    entries_.clear();
    leastRecentlyUsedEntries_.clear();
    frameIdentity_.initialized = false;
    ++frameGeneration_;
}

std::size_t SurfaceClutterTileCache::residentTileCount() const noexcept {
    const std::lock_guard lock{mutex_};
    return entries_.size();
}

bool SurfaceClutterTileCache::containsTile(const SurfaceClutterTileKey& key, std::uint64_t revision) const noexcept {
    const SurfaceClutterTileKey normalizedKey = normalizeSurfaceClutterTileKey(key);
    const std::lock_guard lock{mutex_};
    const auto found = entries_.find(normalizedKey);
    return found != entries_.end() && found->second.revision == revision && found->second.tileData != nullptr;
}

std::uint64_t SurfaceClutterTileCache::ensureChartFrameLocked(std::uint64_t revision, std::uint64_t planetSeed,
                                                              const surfaceExplorer::SurfaceExplorer& explorer,
                                                              double radiusMeters) noexcept {
    if (!frameIdentity_.matches(revision, planetSeed, explorer, radiusMeters)) {
        entries_.clear();
        leastRecentlyUsedEntries_.clear();
        frameIdentity_ = ChartFrameIdentity{
            .revision = revision,
            .planetSeed = planetSeed,
            .chartUp = explorer.up,
            .chartEast = explorer.east,
            .radiusMeters = radiusMeters,
            .initialized = true,
        };
        ++frameGeneration_;
    }
    return frameGeneration_;
}

void SurfaceClutterTileCache::insertLocked(const SurfaceClutterTileKey& normalizedKey, std::uint64_t revision,
                                           std::shared_ptr<const SurfaceClutterTileData> tileData) {
    if (const auto existing = entries_.find(normalizedKey); existing != entries_.end()) {
        existing->second.revision = revision;
        existing->second.tileData = std::move(tileData);
        leastRecentlyUsedEntries_.splice(leastRecentlyUsedEntries_.begin(), leastRecentlyUsedEntries_,
                                         existing->second.leastRecentlyUsedIterator);
        return;
    }
    leastRecentlyUsedEntries_.push_front(normalizedKey);
    entries_.emplace(normalizedKey, Entry{
                                        .key = normalizedKey,
                                        .revision = revision,
                                        .tileData = std::move(tileData),
                                        .leastRecentlyUsedIterator = leastRecentlyUsedEntries_.begin(),
                                    });
    evictExcessEntriesLocked();
}

void SurfaceClutterTileCache::evictExcessEntriesLocked() noexcept {
    while (entries_.size() > maximumResidentTiles_ && !leastRecentlyUsedEntries_.empty()) {
        const SurfaceClutterTileKey evictedKey = leastRecentlyUsedEntries_.back();
        leastRecentlyUsedEntries_.pop_back();
        entries_.erase(evictedKey);
    }
}

std::shared_ptr<const SurfaceClutterTileData> SurfaceClutterTileCache::acquireTileSynchronously(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief& relief, double radiusMeters,
    const SurfaceClutterTileKey& key) {
    const SurfaceClutterTileKey normalizedKey = normalizeSurfaceClutterTileKey(key);
    const std::uint64_t baseRevision = computeSurfaceClutterBaseRevision(relief);
    const std::uint64_t tileRevision =
        computeSurfaceClutterEffectiveTileRevision(relief, explorer, radiusMeters, normalizedKey, baseRevision);
    const std::uint64_t planetSeed = relief.planetaryCells != nullptr ? relief.planetaryCells->planetSeed : 0U;

    std::uint64_t observedGeneration = 0U;
    {
        const std::lock_guard lock{mutex_};
        observedGeneration = ensureChartFrameLocked(baseRevision, planetSeed, explorer, radiusMeters);
        if (const auto found = entries_.find(normalizedKey);
            found != entries_.end() && found->second.revision == tileRevision && found->second.tileData != nullptr) {
            leastRecentlyUsedEntries_.splice(leastRecentlyUsedEntries_.begin(), leastRecentlyUsedEntries_,
                                             found->second.leastRecentlyUsedIterator);
            return found->second.tileData;
        }
    }

    auto generatedTile = std::make_shared<SurfaceClutterTileData>(
        generateSurfaceClutterTile(explorer, relief, radiusMeters, normalizedKey));
    {
        const std::lock_guard lock{mutex_};
        if (frameGeneration_ == observedGeneration) {
            insertLocked(normalizedKey, tileRevision, generatedTile);
        }
    }
    return generatedTile;
}

std::vector<std::shared_ptr<const SurfaceClutterTileData>> SurfaceClutterTileCache::requestVisibleTiles(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief& relief, double radiusMeters,
    std::uint64_t revision, std::span<const SurfaceClutterTileKey> requestedKeys, core::WorkQueue* workQueue,
    std::uint32_t maximumBuildsPerCall, std::size_t* remainingUnbuiltCountOut) {
    const std::uint64_t planetSeed = relief.planetaryCells != nullptr ? relief.planetaryCells->planetSeed : 0U;
    std::vector<std::shared_ptr<const SurfaceClutterTileData>> visibleTiles;
    visibleTiles.reserve(requestedKeys.size());

    std::vector<SurfaceClutterTileKey> pendingBuildKeys;
    std::vector<std::uint64_t> pendingBuildRevisions;
    pendingBuildKeys.reserve(maximumBuildsPerCall);
    pendingBuildRevisions.reserve(maximumBuildsPerCall);

    std::unordered_set<SurfaceClutterTileKey, SurfaceClutterTileKeyHash> deduplicatedKeys;
    deduplicatedKeys.reserve(requestedKeys.size());

    std::uint64_t observedGeneration = 0U;
    std::size_t missingTileCount = 0U;
    {
        const std::lock_guard lock{mutex_};
        observedGeneration = ensureChartFrameLocked(revision, planetSeed, explorer, radiusMeters);
        for (const SurfaceClutterTileKey& rawKey : requestedKeys) {
            const SurfaceClutterTileKey normalizedKey = normalizeSurfaceClutterTileKey(rawKey);
            if (!deduplicatedKeys.insert(normalizedKey).second) {
                continue;
            }
            const std::uint64_t tileRevision =
                computeSurfaceClutterEffectiveTileRevision(relief, explorer, radiusMeters, normalizedKey, revision);
            if (const auto found = entries_.find(normalizedKey); found != entries_.end() &&
                                                                 found->second.revision == tileRevision &&
                                                                 found->second.tileData != nullptr) {
                leastRecentlyUsedEntries_.splice(leastRecentlyUsedEntries_.begin(), leastRecentlyUsedEntries_,
                                                 found->second.leastRecentlyUsedIterator);
                if (!found->second.tileData->empty()) {
                    visibleTiles.push_back(found->second.tileData);
                }
                continue;
            }
            ++missingTileCount;
            if (pendingBuildKeys.size() < static_cast<std::size_t>(maximumBuildsPerCall)) {
                pendingBuildKeys.push_back(normalizedKey);
                pendingBuildRevisions.push_back(tileRevision);
            }
        }
    }

    if (!pendingBuildKeys.empty()) {
        std::vector<std::shared_ptr<const SurfaceClutterTileData>> generatedTiles(pendingBuildKeys.size());
        const auto generateSlot = [&](std::size_t slotIndex) {
            generatedTiles[slotIndex] = std::make_shared<SurfaceClutterTileData>(
                generateSurfaceClutterTile(explorer, relief, radiusMeters, pendingBuildKeys[slotIndex]));
        };
        if (workQueue != nullptr && pendingBuildKeys.size() >= 2U) {
            workQueue->runBatch(pendingBuildKeys.size(), generateSlot);
        } else {
            for (std::size_t slotIndex = 0U; slotIndex < pendingBuildKeys.size(); ++slotIndex) {
                generateSlot(slotIndex);
            }
        }

        const std::lock_guard lock{mutex_};
        if (frameGeneration_ == observedGeneration) {
            for (std::size_t slotIndex = 0U; slotIndex < pendingBuildKeys.size(); ++slotIndex) {
                const SurfaceClutterTileKey& builtKey = pendingBuildKeys[slotIndex];
                const std::shared_ptr<const SurfaceClutterTileData>& builtData = generatedTiles[slotIndex];
                insertLocked(builtKey, pendingBuildRevisions[slotIndex], builtData);
                if (builtData != nullptr && !builtData->empty()) {
                    visibleTiles.push_back(builtData);
                }
            }
        }
    }

    if (remainingUnbuiltCountOut != nullptr) {
        *remainingUnbuiltCountOut =
            missingTileCount > pendingBuildKeys.size() ? (missingTileCount - pendingBuildKeys.size()) : 0U;
    }
    return visibleTiles;
}

} // namespace derivean::engine::surfaceClutter
