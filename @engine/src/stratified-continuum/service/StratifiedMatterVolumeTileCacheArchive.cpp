#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <utility>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

void StratifiedMatterVolumeTileCache::recordLocalizedTileSetMutationLocked(
    std::span<const std::shared_ptr<const StratifiedMatterVolumeTile>> affectedTiles) noexcept {
    if (affectedTiles.empty()) {
        return;
    }
    const std::uint64_t nextRevision = mutationRevision_.load(std::memory_order_relaxed) + 1U;
    bool recordedAny = false;
    for (const auto& affectedTile : affectedTiles) {
        if (affectedTile) {
            mutationFootprintHistory_.recordLocalizedFootprint(
                buildFullStratifiedTileMutationFootprint(*affectedTile, nextRevision));
            recordedAny = true;
        }
    }
    if (!recordedAny) {
        mutationFootprintHistory_.recordFullInvalidation(nextRevision);
    }
    mutationRevision_.store(nextRevision, std::memory_order_release);
}

std::shared_ptr<StratifiedMatterVolumeTile> StratifiedMatterVolumeTileCache::restoreArchivedTileAndRecordMutationLocked(
    const StratifiedMatterVolumeTileKey& tileKey) {
    auto restored = takeArchivedTileLocked(tileKey);
    if (!restored) {
        return nullptr;
    }
    std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> affectedTiles;
    const bool evictedOrReplacedActiveTile = storeTileLocked(restored, &affectedTiles);
    if (restored->active) {
        affectedTiles.push_back(restored);
    }
    if (restored->active || evictedOrReplacedActiveTile) {
        recordLocalizedTileSetMutationLocked(affectedTiles);
    }
    return restored;
}

void StratifiedMatterVolumeTileCache::archiveMutatedSlotLocked(const CacheSlot& slot) {
    if (maximumArchivedMutatedTiles_ == 0U || !slot.tile || !slot.tile->hasLiveMutation) {
        return;
    }
    const StratifiedMatterVolumeTile& sourceTile = *slot.tile;
    if (const auto existing = archivedMutatedMap_.find(sourceTile.key); existing != archivedMutatedMap_.end()) {
        archivedMutatedList_.erase(existing->second);
        archivedMutatedMap_.erase(existing);
    }
    while (archivedMutatedList_.size() >= maximumArchivedMutatedTiles_ && !archivedMutatedList_.empty()) {
        archivedMutatedMap_.erase(archivedMutatedList_.back().key);
        archivedMutatedList_.pop_back();
    }

    ArchivedStratifiedMatterVolumeTile archived{
        .key = sourceTile.key,
        .centerDirectionUnit = sourceTile.centerDirectionUnit,
        .eastAxisUnit = sourceTile.eastAxisUnit,
        .northAxisUnit = sourceTile.northAxisUnit,
        .planetRadiusMeters = sourceTile.planetRadiusMeters,
        .halfExtentEastMeters = sourceTile.halfExtentEastMeters,
        .halfExtentNorthMeters = sourceTile.halfExtentNorthMeters,
        .edgeBlendMarginMeters = sourceTile.edgeBlendMarginMeters,
        .active = sourceTile.active,
        .tileRevision = sourceTile.tileRevision,
        .lastAdvancedPhysicalSeconds = slot.lastAdvancedPhysicalSeconds,
        .lastAdvancedQuantumIndex = slot.lastAdvancedQuantumIndex,
        .catalog = sourceTile.catalog,
        .volume = sourceTile.volume,
    };
    archived.volume.spans.shrink_to_fit();
    archived.volume.columnSpanOffsets.shrink_to_fit();
    const StratifiedMatterVolumeTileKey archivedKey = archived.key;
    archivedMutatedList_.push_front(std::move(archived));
    archivedMutatedMap_.emplace(archivedKey, archivedMutatedList_.begin());
}

std::shared_ptr<StratifiedMatterVolumeTile> StratifiedMatterVolumeTileCache::takeArchivedTileLocked(
    const StratifiedMatterVolumeTileKey& tileKey) {
    const auto iterator = archivedMutatedMap_.find(tileKey);
    if (iterator == archivedMutatedMap_.end()) {
        return nullptr;
    }
    ArchivedStratifiedMatterVolumeTile archived = std::move(*iterator->second);
    archivedMutatedList_.erase(iterator->second);
    archivedMutatedMap_.erase(iterator);

    auto restored = std::make_shared<StratifiedMatterVolumeTile>(StratifiedMatterVolumeTile{
        .key = archived.key,
        .centerDirectionUnit = archived.centerDirectionUnit,
        .eastAxisUnit = archived.eastAxisUnit,
        .northAxisUnit = archived.northAxisUnit,
        .planetRadiusMeters = archived.planetRadiusMeters,
        .halfExtentEastMeters = archived.halfExtentEastMeters,
        .halfExtentNorthMeters = archived.halfExtentNorthMeters,
        .edgeBlendMarginMeters = archived.edgeBlendMarginMeters,
        .active = archived.active,
        .hasLiveMutation = true,
        .tileRevision = archived.tileRevision,
        .lastAdvancedPhysicalSeconds = archived.lastAdvancedPhysicalSeconds,
        .lastAdvancedQuantumIndex = archived.lastAdvancedQuantumIndex,
        .catalog = archived.catalog,
        .volume = std::move(archived.volume),
    });
    refreshStratifiedTileEnvelope(*restored);
    return restored;
}

bool StratifiedMatterVolumeTileCache::tryCommitSteppedVolumeFromSnapshot(
    const StratifiedMatterVolumeTileKey& tileKey, const StratifiedMatterVolumeTile* expectedSnapshot,
    StratifiedMatterVolume&& nextVolume, const StratifiedTileDirtyBounds& dirtyBounds,
    std::optional<std::uint64_t> nextQuantumIndex, std::optional<double> nextPhysicalSeconds) {
    if (expectedSnapshot == nullptr) {
        return false;
    }
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(tileKey);
    if (iterator == indexMap_.end() || iterator->second->tile.get() != expectedSnapshot) {
        return false;
    }
    const CacheSlot& slot = *iterator->second;
    const StratifiedMatterVolumeTile& sourceTile = *slot.tile;
    const std::uint64_t committedQuantumIndex = nextQuantumIndex.value_or(slot.lastAdvancedQuantumIndex);
    const double committedPhysicalSeconds = nextPhysicalSeconds.value_or(slot.lastAdvancedPhysicalSeconds);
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
        .lastAdvancedPhysicalSeconds = committedPhysicalSeconds,
        .lastAdvancedQuantumIndex = committedQuantumIndex,
        .catalog = sourceTile.catalog,
        .volume = std::move(nextVolume),
    });
    refreshStratifiedTileEnvelope(*updatedTile);
    publishMutatedTileLocked(iterator->second, std::move(updatedTile), dirtyBounds);
    return true;
}

bool StratifiedMatterVolumeTileCache::tryAdvanceCleanTileTimestampFromSnapshot(
    const StratifiedMatterVolumeTileKey& tileKey, const StratifiedMatterVolumeTile* expectedSnapshot,
    std::uint64_t nextQuantumIndex, double nextPhysicalSeconds) noexcept {
    if (expectedSnapshot == nullptr || !std::isfinite(nextPhysicalSeconds)) {
        return false;
    }
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(tileKey);
    if (iterator == indexMap_.end() || iterator->second->tile.get() != expectedSnapshot) {
        return false;
    }
    if (nextQuantumIndex >= iterator->second->lastAdvancedQuantumIndex) {
        iterator->second->lastAdvancedQuantumIndex = nextQuantumIndex;
        iterator->second->lastAdvancedPhysicalSeconds = nextPhysicalSeconds;
    }
    return true;
}

bool StratifiedMatterVolumeTileCache::restoreArchivedExplicitTilesCoveringDirection(const glm::dvec3& unitDirection) {
    const std::lock_guard lock{mutex_};
    if (archivedMutatedList_.empty()) {
        return false;
    }
    std::vector<StratifiedMatterVolumeTileKey> matchingKeys{};
    for (const ArchivedStratifiedMatterVolumeTile& archived : archivedMutatedList_) {
        if (!archived.active || archived.key.cubeFaceIndex != explicitStratifiedTileCubeFaceIndex) {
            continue;
        }
        StratifiedMatterVolumeTile projectionProbe{};
        projectionProbe.centerDirectionUnit = archived.centerDirectionUnit;
        projectionProbe.eastAxisUnit = archived.eastAxisUnit;
        projectionProbe.northAxisUnit = archived.northAxisUnit;
        projectionProbe.planetRadiusMeters = archived.planetRadiusMeters;
        projectionProbe.halfExtentEastMeters = archived.halfExtentEastMeters;
        projectionProbe.halfExtentNorthMeters = archived.halfExtentNorthMeters;
        projectionProbe.edgeBlendMarginMeters = archived.edgeBlendMarginMeters;
        glm::dvec2 localMeters{0.0, 0.0};
        double blendWeight = 0.0;
        if (projectDirectionToStratifiedTileMeters(projectionProbe, unitDirection, localMeters, blendWeight)) {
            matchingKeys.push_back(archived.key);
        }
    }
    if (matchingKeys.empty()) {
        return false;
    }
    bool restoredAny = false;
    std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> affectedTiles;
    for (const StratifiedMatterVolumeTileKey& key : matchingKeys) {
        if (auto restored = takeArchivedTileLocked(key)) {
            const std::shared_ptr<const StratifiedMatterVolumeTile> restoredReference = restored;
            static_cast<void>(storeTileLocked(std::move(restored), &affectedTiles));
            affectedTiles.push_back(restoredReference);
            restoredAny = true;
        }
    }
    if (restoredAny) {
        recordLocalizedTileSetMutationLocked(affectedTiles);
    }
    return restoredAny;
}

} // namespace derivean::engine::stratifiedContinuum
