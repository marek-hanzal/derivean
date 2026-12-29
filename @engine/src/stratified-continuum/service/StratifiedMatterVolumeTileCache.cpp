#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <utility>

namespace derivean::engine::stratifiedContinuum {

StratifiedMatterVolumeTileCache::StratifiedMatterVolumeTileCache(std::size_t maximumResidentTiles,
                                                                 double defaultTileEdgeMeters)
    : maximumResidentTiles_(std::max<std::size_t>(maximumResidentTiles, 1U)),
      defaultTileEdgeMeters_(std::max(defaultTileEdgeMeters, 8.0)) {
    indexMap_.reserve(maximumResidentTiles_);
}

void StratifiedMatterVolumeTileCache::refreshAggregateBoundsLocked() noexcept {
    bool anyActive = false;
    double maximumMeters = -std::numeric_limits<double>::infinity();
    for (const CacheSlot& slot : recencyList_) {
        if (slot.tile && slot.tile->active) {
            anyActive = true;
            maximumMeters = std::max(maximumMeters, slot.tile->maximumElevationMeters);
        }
    }
    hasActiveTile_.store(anyActive, std::memory_order_release);
    maximumElevationMeters_.store(std::isfinite(maximumMeters) ? maximumMeters : -1.0e9, std::memory_order_release);
}

bool StratifiedMatterVolumeTileCache::storeTileLocked(std::shared_ptr<StratifiedMatterVolumeTile> tile) {
    if (!tile) {
        return false;
    }
    const StratifiedMatterVolumeTileKey key = tile->key;
    if (const auto iterator = indexMap_.find(key); iterator != indexMap_.end()) {
        const bool displacedActiveTile = iterator->second->tile && iterator->second->tile->active;
        iterator->second->tile = std::move(tile);
        recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
        refreshAggregateBoundsLocked();
        return displacedActiveTile;
    }
    const auto isCleanEvictableSlot = [](const CacheSlot& slot) noexcept {
        return !slot.tile || !slot.tile->hasLiveMutation;
    };
    std::size_t cleanResidentCount = 0U;
    for (const CacheSlot& slot : recencyList_) {
        if (isCleanEvictableSlot(slot)) {
            ++cleanResidentCount;
        }
    }
    // Never evict live-mutated DayTime tiles (tileRevision > 0) during clean-tile LRU sweeps; they persist until
    // clear() or a geological epoch reset allocates a fresh cache.
    bool evictedActiveTile = false;
    while (cleanResidentCount >= maximumResidentTiles_ && !recencyList_.empty()) {
        auto victimIterator = recencyList_.end();
        for (auto reverseIterator = recencyList_.rbegin(); reverseIterator != recencyList_.rend(); ++reverseIterator) {
            if (isCleanEvictableSlot(*reverseIterator)) {
                victimIterator = std::prev(reverseIterator.base());
                break;
            }
        }
        if (victimIterator == recencyList_.end()) {
            break;
        }
        if (victimIterator->tile && victimIterator->tile->active) {
            evictedActiveTile = true;
        }
        indexMap_.erase(victimIterator->key);
        recencyList_.erase(victimIterator);
        --cleanResidentCount;
    }
    recencyList_.push_front(CacheSlot{.key = key, .tile = std::move(tile)});
    indexMap_.emplace(key, recencyList_.begin());
    refreshAggregateBoundsLocked();
    return evictedActiveTile;
}

std::shared_ptr<const StratifiedMatterVolumeTile> StratifiedMatterVolumeTileCache::acquireOrCompileTile(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, const glm::dvec3& unitDirection,
    double planetRadiusMeters, const StratifiedTileCompilationParameters& parameters) {
    const double tileEdgeMeters =
        static_cast<double>(std::max(parameters.columnCountEast, parameters.columnCountNorth)) *
        std::clamp(parameters.columnSpacingMeters, 0.25, 2.0);
    const double tilePitchMeters =
        computeStratifiedTileNominalPitchMeters(tileEdgeMeters, parameters.edgeBlendMarginMeters);
    const StratifiedMatterVolumeTileKey key =
        locateStratifiedContinuumTileKey(unitDirection, planetRadiusMeters, tilePitchMeters);
    {
        const std::lock_guard lock{mutex_};
        if (const auto iterator = indexMap_.find(key); iterator != indexMap_.end()) {
            recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
            return iterator->second->tile;
        }
    }
    auto compiled = compileRegionalStratifiedMatterVolumeTile(planetary, key, planetRadiusMeters, parameters);
    {
        const std::lock_guard lock{mutex_};
        if (const auto iterator = indexMap_.find(key); iterator != indexMap_.end()) {
            return iterator->second->tile;
        }
        const bool evictedOrReplacedActiveTile = storeTileLocked(compiled);
        if ((compiled && compiled->active) || evictedOrReplacedActiveTile) {
            const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
            mutationFootprintHistory_.recordFullInvalidation(nextRevision);
            mutationRevision_.store(nextRevision, std::memory_order_release);
        }
    }
    return compiled;
}

void StratifiedMatterVolumeTileCache::registerMutableTile(std::shared_ptr<StratifiedMatterVolumeTile> tile) {
    if (!tile) {
        return;
    }
    refreshStratifiedTileEnvelope(*tile);
    const std::lock_guard lock{mutex_};
    static_cast<void>(storeTileLocked(std::move(tile)));
    const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
    mutationFootprintHistory_.recordFullInvalidation(nextRevision);
    mutationRevision_.store(nextRevision, std::memory_order_release);
}

bool StratifiedMatterVolumeTileCache::mutateResidentTile(
    const StratifiedMatterVolumeTileKey& tileKey, const std::function<void(StratifiedMatterVolumeTile&)>& mutator) {
    if (!mutator) {
        return false;
    }
    return mutateResidentTileWithDirtyBounds(
        tileKey, [&](StratifiedMatterVolumeTile& tile, StratifiedTileDirtyBounds& dirtyBounds) {
            mutator(tile);
            dirtyBounds.hasVisualOrCollisionChange = true;
            dirtyBounds.fullTileDirty = true;
            return true;
        });
}

void StratifiedMatterVolumeTileCache::publishMutatedTileLocked(SlotList::iterator slotIterator,
                                                               std::shared_ptr<StratifiedMatterVolumeTile> updatedTile,
                                                               const StratifiedTileDirtyBounds& dirtyBounds) {
    slotIterator->tile = std::move(updatedTile);
    recencyList_.splice(recencyList_.begin(), recencyList_, slotIterator);
    refreshAggregateBoundsLocked();
    if (dirtyBounds.hasVisualOrCollisionChange) {
        const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
        if (dirtyBounds.fullTileDirty) {
            mutationFootprintHistory_.recordFullInvalidation(nextRevision);
        } else {
            mutationFootprintHistory_.recordLocalizedFootprint(
                buildStratifiedTileMutationFootprint(*slotIterator->tile, dirtyBounds, nextRevision));
        }
        mutationRevision_.store(nextRevision, std::memory_order_release);
    }
}

bool StratifiedMatterVolumeTileCache::mutateResidentTileWithDirtyBounds(
    const StratifiedMatterVolumeTileKey& tileKey,
    const std::function<bool(StratifiedMatterVolumeTile&, StratifiedTileDirtyBounds&)>& mutator) {
    if (!mutator) {
        return false;
    }
    for (;;) {
        std::shared_ptr<const StratifiedMatterVolumeTile> snapshotTile;
        {
            const std::lock_guard lock{mutex_};
            const auto iterator = indexMap_.find(tileKey);
            if (iterator == indexMap_.end() || !iterator->second->tile) {
                return false;
            }
            snapshotTile = iterator->second->tile;
        }
        // Copy-on-write snapshot mutated outside mutex_ so concurrent rendering and collision readers never stall.
        auto updatedTile = std::make_shared<StratifiedMatterVolumeTile>(*snapshotTile);
        StratifiedTileDirtyBounds dirtyBounds{};
        if (!mutator(*updatedTile, dirtyBounds)) {
            return false;
        }
        refreshStratifiedTileEnvelope(*updatedTile);
        updatedTile->hasLiveMutation = true;
        updatedTile->tileRevision = snapshotTile->tileRevision + 1U;
        {
            const std::lock_guard lock{mutex_};
            const auto iterator = indexMap_.find(tileKey);
            if (iterator == indexMap_.end() || !iterator->second->tile) {
                return false;
            }
            if (iterator->second->tile != snapshotTile) {
                continue;
            }
            publishMutatedTileLocked(iterator->second, std::move(updatedTile), dirtyBounds);
            return true;
        }
    }
}

bool StratifiedMatterVolumeTileCache::tryCommitSteppedVolumeFromSnapshot(
    const StratifiedMatterVolumeTileKey& tileKey, const StratifiedMatterVolumeTile* expectedSnapshot,
    StratifiedMatterVolume&& nextVolume, const StratifiedTileDirtyBounds& dirtyBounds) {
    if (expectedSnapshot == nullptr) {
        return false;
    }
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(tileKey);
    if (iterator == indexMap_.end() || iterator->second->tile.get() != expectedSnapshot) {
        return false;
    }
    const StratifiedMatterVolumeTile& sourceTile = *iterator->second->tile;
    auto updatedTile = std::make_shared<StratifiedMatterVolumeTile>(StratifiedMatterVolumeTile{
        .key = sourceTile.key,
        .centerDirectionUnit = sourceTile.centerDirectionUnit,
        .eastAxisUnit = sourceTile.eastAxisUnit,
        .northAxisUnit = sourceTile.northAxisUnit,
        .planetRadiusMeters = sourceTile.planetRadiusMeters,
        .halfExtentEastMeters = sourceTile.halfExtentEastMeters,
        .halfExtentNorthMeters = sourceTile.halfExtentNorthMeters,
        .edgeBlendMarginMeters = sourceTile.edgeBlendMarginMeters,
        .minimumElevationMeters = sourceTile.minimumElevationMeters,
        .maximumElevationMeters = sourceTile.maximumElevationMeters,
        .hasMultiSpanAirGaps = sourceTile.hasMultiSpanAirGaps,
        .active = sourceTile.active,
        .hasLiveMutation = true,
        .tileRevision = sourceTile.tileRevision + 1U,
        .catalog = sourceTile.catalog,
        .volume = std::move(nextVolume),
    });
    refreshStratifiedTileEnvelope(*updatedTile);
    publishMutatedTileLocked(iterator->second, std::move(updatedTile), dirtyBounds);
    return true;
}

void StratifiedMatterVolumeTileCache::clear() noexcept {
    const std::lock_guard lock{mutex_};
    indexMap_.clear();
    recencyList_.clear();
    refreshAggregateBoundsLocked();
    const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
    mutationFootprintHistory_.recordFullInvalidation(nextRevision);
    mutationRevision_.store(nextRevision, std::memory_order_release);
}

} // namespace derivean::engine::stratifiedContinuum
