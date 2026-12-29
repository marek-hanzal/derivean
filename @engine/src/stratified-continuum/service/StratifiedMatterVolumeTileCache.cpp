#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <utility>

namespace derivean::engine::stratifiedContinuum {

StratifiedMatterVolumeTileCache::StratifiedMatterVolumeTileCache(std::size_t maximumResidentTiles,
                                                                 double defaultTileEdgeMeters,
                                                                 std::size_t maximumArchivedMutatedTiles)
    : maximumResidentTiles_(std::max<std::size_t>(maximumResidentTiles, 1U)),
      defaultTileEdgeMeters_(std::max(defaultTileEdgeMeters, 8.0)),
      maximumArchivedMutatedTiles_(maximumArchivedMutatedTiles) {
    indexMap_.reserve(maximumResidentTiles_);
    archivedMutatedMap_.reserve(std::min<std::size_t>(maximumArchivedMutatedTiles_, 64U));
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
    if (const auto archivedIterator = archivedMutatedMap_.find(key); archivedIterator != archivedMutatedMap_.end()) {
        archivedMutatedList_.erase(archivedIterator->second);
        archivedMutatedMap_.erase(archivedIterator);
    }
    if (const auto iterator = indexMap_.find(key); iterator != indexMap_.end()) {
        const bool displacedActiveTile = iterator->second->tile && iterator->second->tile->active;
        iterator->second->lastAdvancedPhysicalSeconds = tile->lastAdvancedPhysicalSeconds;
        iterator->second->lastAdvancedQuantumIndex = tile->lastAdvancedQuantumIndex;
        iterator->second->tile = std::move(tile);
        recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
        refreshAggregateBoundsLocked();
        return displacedActiveTile;
    }

    const auto isCleanEvictableSlot = [](const CacheSlot& slot) noexcept {
        return !slot.tile || !slot.tile->hasLiveMutation;
    };
    bool evictedActiveTile = false;
    // Evict least-recently-used clean tiles first so resident live-mutated tiles stay warm; when resident
    // capacity is saturated solely with mutated tiles, spill the oldest mutated tile into the compact archive.
    while (recencyList_.size() >= maximumResidentTiles_ && !recencyList_.empty()) {
        auto victimIterator = recencyList_.end();
        for (auto reverseIterator = recencyList_.rbegin(); reverseIterator != recencyList_.rend(); ++reverseIterator) {
            if (isCleanEvictableSlot(*reverseIterator)) {
                victimIterator = std::prev(reverseIterator.base());
                break;
            }
        }
        if (victimIterator == recencyList_.end()) {
            victimIterator = std::prev(recencyList_.end());
        }
        if (victimIterator->tile && victimIterator->tile->active) {
            evictedActiveTile = true;
        }
        if (victimIterator->tile && victimIterator->tile->hasLiveMutation) {
            archiveMutatedSlotLocked(*victimIterator);
        }
        indexMap_.erase(victimIterator->key);
        recencyList_.erase(victimIterator);
    }

    const double lastAdvancedPhysicalSeconds = tile->lastAdvancedPhysicalSeconds;
    const std::uint64_t lastAdvancedQuantumIndex = tile->lastAdvancedQuantumIndex;
    recencyList_.push_front(CacheSlot{
        .key = key,
        .tile = std::move(tile),
        .lastAdvancedPhysicalSeconds = lastAdvancedPhysicalSeconds,
        .lastAdvancedQuantumIndex = lastAdvancedQuantumIndex,
    });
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
        if (auto restored = takeArchivedTileLocked(key)) {
            const bool evictedOrReplacedActiveTile = storeTileLocked(restored);
            if (restored->active || evictedOrReplacedActiveTile) {
                const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
                mutationFootprintHistory_.recordFullInvalidation(nextRevision);
                mutationRevision_.store(nextRevision, std::memory_order_release);
            }
            return restored;
        }
    }
    auto compiled = compileRegionalStratifiedMatterVolumeTile(planetary, key, planetRadiusMeters, parameters);
    {
        const std::lock_guard lock{mutex_};
        if (const auto iterator = indexMap_.find(key); iterator != indexMap_.end()) {
            return iterator->second->tile;
        }
        if (auto restored = takeArchivedTileLocked(key)) {
            const bool evictedOrReplacedActiveTile = storeTileLocked(restored);
            if (restored->active || evictedOrReplacedActiveTile) {
                const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
                mutationFootprintHistory_.recordFullInvalidation(nextRevision);
                mutationRevision_.store(nextRevision, std::memory_order_release);
            }
            return restored;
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
    slotIterator->lastAdvancedPhysicalSeconds = updatedTile->lastAdvancedPhysicalSeconds;
    slotIterator->lastAdvancedQuantumIndex = updatedTile->lastAdvancedQuantumIndex;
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
        double slotLastAdvancedPhysicalSeconds = 0.0;
        std::uint64_t slotLastAdvancedQuantumIndex = 0U;
        {
            const std::lock_guard lock{mutex_};
            const auto iterator = indexMap_.find(tileKey);
            if (iterator == indexMap_.end() || !iterator->second->tile) {
                return false;
            }
            snapshotTile = iterator->second->tile;
            slotLastAdvancedPhysicalSeconds = iterator->second->lastAdvancedPhysicalSeconds;
            slotLastAdvancedQuantumIndex = iterator->second->lastAdvancedQuantumIndex;
        }
        // Copy-on-write snapshot mutated outside mutex_ so concurrent rendering and collision readers never stall.
        auto updatedTile = std::make_shared<StratifiedMatterVolumeTile>(*snapshotTile);
        updatedTile->lastAdvancedPhysicalSeconds = slotLastAdvancedPhysicalSeconds;
        updatedTile->lastAdvancedQuantumIndex = slotLastAdvancedQuantumIndex;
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

void StratifiedMatterVolumeTileCache::clear() noexcept {
    const std::lock_guard lock{mutex_};
    indexMap_.clear();
    recencyList_.clear();
    archivedMutatedMap_.clear();
    archivedMutatedList_.clear();
    refreshAggregateBoundsLocked();
    const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
    mutationFootprintHistory_.recordFullInvalidation(nextRevision);
    mutationRevision_.store(nextRevision, std::memory_order_release);
}

} // namespace derivean::engine::stratifiedContinuum
