// Cohesive StratifiedMatterVolumeTileCache mutation and LRU residence management (298 lines): coordinates
// mutex-protected hot/cold split slot replacement, clean-first eviction, copy-on-write mutation publication, and
// invalidation.
#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::engine::stratifiedContinuum {
namespace {

[[nodiscard]] StratifiedMatterVolumeTileCache::ResidentTileSlotHot makeResidentTileSlotHot(
    const StratifiedMatterVolumeTile& tile) noexcept {
    return StratifiedMatterVolumeTileCache::ResidentTileSlotHot{
        .tilePointer = &tile,
        .maximumElevationMeters = tile.maximumElevationMeters,
        .key = tile.key,
        .active = tile.active,
        .hasLiveMutation = tile.hasLiveMutation,
    };
}

} // namespace

StratifiedMatterVolumeTileCache::StratifiedMatterVolumeTileCache(std::size_t maximumResidentTiles,
                                                                 double defaultTileEdgeMeters,
                                                                 std::size_t maximumArchivedMutatedTiles)
    : maximumResidentTiles_(std::max<std::size_t>(maximumResidentTiles, 1U)),
      defaultTileEdgeMeters_(std::max(defaultTileEdgeMeters, 8.0)),
      maximumArchivedMutatedTiles_(maximumArchivedMutatedTiles) {
    residentSlots_.reserve(maximumResidentTiles_);
    indexMap_.reserve(maximumResidentTiles_);
    const std::size_t initialArchiveReservation = std::min<std::size_t>(maximumArchivedMutatedTiles_, 64U);
    archivedMutatedSlots_.reserve(initialArchiveReservation);
    archivedMutatedMap_.reserve(initialArchiveReservation);
}

void StratifiedMatterVolumeTileCache::refreshAggregateBoundsLocked() noexcept {
    bool anyActive = false;
    double maximumMeters = -std::numeric_limits<double>::infinity();
    for (const ResidentTileSlotHot& hotSlot : residentSlots_.hotSpan()) {
        if (hotSlot.tilePointer != nullptr && hotSlot.active) {
            anyActive = true;
            maximumMeters = std::max(maximumMeters, hotSlot.maximumElevationMeters);
        }
    }
    hasActiveTile_.store(anyActive, std::memory_order_release);
    maximumElevationMeters_.store(std::isfinite(maximumMeters) ? maximumMeters : -1.0e9, std::memory_order_release);
}

bool StratifiedMatterVolumeTileCache::storeTileLocked(
    std::shared_ptr<StratifiedMatterVolumeTile> tile,
    std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>>* displacedActiveTilesOut) {
    if (!tile) {
        return false;
    }
    const StratifiedMatterVolumeTileKey key = tile->key;
    if (const auto archivedIterator = archivedMutatedMap_.find(key); archivedIterator != archivedMutatedMap_.end()) {
        static_cast<void>(archivedMutatedSlots_.erase(archivedIterator->second));
        archivedMutatedMap_.erase(archivedIterator);
    }
    if (const auto iterator = indexMap_.find(key); iterator != indexMap_.end()) {
        const ResidentTileHandle existingHandle = iterator->second;
        ResidentTileSlotHot* existingHot = residentSlots_.findHot(existingHandle);
        ResidentTileSlotCold* existingCold = residentSlots_.findCold(existingHandle);
        if (existingHot != nullptr && existingCold != nullptr) {
            const bool displacedActiveTile = existingHot->tilePointer != nullptr && existingHot->active;
            if (displacedActiveTile && displacedActiveTilesOut != nullptr) {
                displacedActiveTilesOut->push_back(existingCold->tile);
            }
            *existingHot = makeResidentTileSlotHot(*tile);
            existingCold->lastAdvancedPhysicalSeconds = tile->lastAdvancedPhysicalSeconds;
            existingCold->lastAdvancedQuantumIndex = tile->lastAdvancedQuantumIndex;
            existingCold->tile = std::move(tile);
            static_cast<void>(residentSlots_.touchMostRecentlyUsed(existingHandle));
            refreshAggregateBoundsLocked();
            return displacedActiveTile;
        }
        indexMap_.erase(iterator);
    }

    const auto isCleanEvictableSlot = [](const ResidentTileSlotHot& hotSlot) noexcept {
        return hotSlot.tilePointer == nullptr || !hotSlot.hasLiveMutation;
    };
    bool evictedActiveTile = false;
    // Evict least-recently-used clean tiles first so resident live-mutated tiles stay warm; when resident
    // capacity is saturated solely with mutated tiles, spill the oldest mutated tile into the compact archive.
    while (residentSlots_.size() >= maximumResidentTiles_ && !residentSlots_.empty()) {
        ResidentTileHandle victimHandle = residentSlots_.findLeastRecentlyUsedHandleMatchingHot(isCleanEvictableSlot);
        if (!victimHandle.isValid()) {
            victimHandle = residentSlots_.leastRecentlyUsedHandle();
        }
        const ResidentTileSlotHot* victimHot = residentSlots_.findHot(victimHandle);
        const ResidentTileSlotCold* victimCold = residentSlots_.findCold(victimHandle);
        if (victimHot == nullptr || victimCold == nullptr) {
            break;
        }
        const StratifiedMatterVolumeTileKey victimKey = victimHot->key;
        if (victimHot->tilePointer != nullptr && victimHot->active) {
            evictedActiveTile = true;
            if (displacedActiveTilesOut != nullptr) {
                displacedActiveTilesOut->push_back(victimCold->tile);
            }
        }
        if (victimHot->tilePointer != nullptr && victimHot->hasLiveMutation) {
            archiveMutatedSlotLocked(*victimCold);
        }
        indexMap_.erase(victimKey);
        static_cast<void>(residentSlots_.erase(victimHandle));
    }

    const ResidentTileSlotHot insertedHot = makeResidentTileSlotHot(*tile);
    const double lastAdvancedPhysicalSeconds = tile->lastAdvancedPhysicalSeconds;
    const std::uint64_t lastAdvancedQuantumIndex = tile->lastAdvancedQuantumIndex;
    const ResidentTileHandle insertedHandle = residentSlots_.emplaceMostRecentlyUsed(
        insertedHot, ResidentTileSlotCold{
                         .tile = std::move(tile),
                         .lastAdvancedPhysicalSeconds = lastAdvancedPhysicalSeconds,
                         .lastAdvancedQuantumIndex = lastAdvancedQuantumIndex,
                     });
    try {
        indexMap_.emplace(key, insertedHandle);
    } catch (...) {
        static_cast<void>(residentSlots_.erase(insertedHandle));
        throw;
    }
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
            if (const ResidentTileSlotCold* residentCold = residentSlots_.findCold(iterator->second);
                residentCold != nullptr) {
                static_cast<void>(residentSlots_.touchMostRecentlyUsed(iterator->second));
                return residentCold->tile;
            }
        }
        if (auto restored = restoreArchivedTileAndRecordMutationLocked(key)) {
            return restored;
        }
    }
    auto compiled = compileRegionalStratifiedMatterVolumeTile(planetary, key, planetRadiusMeters, parameters);
    {
        const std::lock_guard lock{mutex_};
        if (const auto iterator = indexMap_.find(key); iterator != indexMap_.end()) {
            if (const ResidentTileSlotCold* residentCold = residentSlots_.findCold(iterator->second);
                residentCold != nullptr) {
                return residentCold->tile;
            }
        }
        if (auto restored = restoreArchivedTileAndRecordMutationLocked(key)) {
            return restored;
        }
        std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> affectedTiles;
        const bool evictedOrReplacedActiveTile = storeTileLocked(compiled, &affectedTiles);
        if (compiled && compiled->active) {
            affectedTiles.push_back(compiled);
        }
        if ((compiled && compiled->active) || evictedOrReplacedActiveTile) {
            recordLocalizedTileSetMutationLocked(affectedTiles);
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
    std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> affectedTiles;
    const std::shared_ptr<const StratifiedMatterVolumeTile> registeredTile = tile;
    static_cast<void>(storeTileLocked(std::move(tile), &affectedTiles));
    affectedTiles.push_back(registeredTile);
    recordLocalizedTileSetMutationLocked(affectedTiles);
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

void StratifiedMatterVolumeTileCache::publishMutatedTileLocked(ResidentTileHandle slotHandle,
                                                               std::shared_ptr<StratifiedMatterVolumeTile> updatedTile,
                                                               const StratifiedTileDirtyBounds& dirtyBounds) {
    ResidentTileSlotHot* hotSlot = residentSlots_.findHot(slotHandle);
    ResidentTileSlotCold* coldSlot = residentSlots_.findCold(slotHandle);
    if (hotSlot == nullptr || coldSlot == nullptr || !updatedTile) {
        return;
    }
    *hotSlot = makeResidentTileSlotHot(*updatedTile);
    coldSlot->lastAdvancedPhysicalSeconds = updatedTile->lastAdvancedPhysicalSeconds;
    coldSlot->lastAdvancedQuantumIndex = updatedTile->lastAdvancedQuantumIndex;
    coldSlot->tile = std::move(updatedTile);
    static_cast<void>(residentSlots_.touchMostRecentlyUsed(slotHandle));
    refreshAggregateBoundsLocked();
    if (dirtyBounds.hasVisualOrCollisionChange) {
        const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
        if (dirtyBounds.fullTileDirty) {
            mutationFootprintHistory_.recordLocalizedFootprint(
                buildFullStratifiedTileMutationFootprint(*coldSlot->tile, nextRevision));
        } else {
            mutationFootprintHistory_.recordLocalizedFootprint(
                buildStratifiedTileMutationFootprint(*coldSlot->tile, dirtyBounds, nextRevision));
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
            const ResidentTileSlotCold* coldSlot =
                iterator != indexMap_.end() ? residentSlots_.findCold(iterator->second) : nullptr;
            if (coldSlot == nullptr || !coldSlot->tile) {
                return false;
            }
            snapshotTile = coldSlot->tile;
            slotLastAdvancedPhysicalSeconds = coldSlot->lastAdvancedPhysicalSeconds;
            slotLastAdvancedQuantumIndex = coldSlot->lastAdvancedQuantumIndex;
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
            const ResidentTileSlotHot* hotSlot =
                iterator != indexMap_.end() ? residentSlots_.findHot(iterator->second) : nullptr;
            if (hotSlot == nullptr || hotSlot->tilePointer == nullptr) {
                return false;
            }
            if (hotSlot->tilePointer != snapshotTile.get()) {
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
    residentSlots_.clear();
    archivedMutatedMap_.clear();
    archivedMutatedSlots_.clear();
    refreshAggregateBoundsLocked();
    const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
    mutationFootprintHistory_.recordFullInvalidation(nextRevision);
    mutationRevision_.store(nextRevision, std::memory_order_release);
}

} // namespace derivean::engine::stratifiedContinuum
