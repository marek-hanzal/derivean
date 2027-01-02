#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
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

void StratifiedMatterVolumeTileCache::archiveMutatedSlotLocked(const ResidentTileSlotCold& coldSlot) {
    if (maximumArchivedMutatedTiles_ == 0U || !coldSlot.tile || !coldSlot.tile->hasLiveMutation) {
        return;
    }
    const StratifiedMatterVolumeTile& sourceTile = *coldSlot.tile;
    if (const auto existing = archivedMutatedMap_.find(sourceTile.key); existing != archivedMutatedMap_.end()) {
        static_cast<void>(archivedMutatedSlots_.erase(existing->second));
        archivedMutatedMap_.erase(existing);
    }
    while (archivedMutatedSlots_.size() >= maximumArchivedMutatedTiles_ && !archivedMutatedSlots_.empty()) {
        const ArchivedTileHandle victimHandle = archivedMutatedSlots_.leastRecentlyUsedHandle();
        const ArchivedTileSlotHot* victimHot = archivedMutatedSlots_.findHot(victimHandle);
        if (victimHot == nullptr) {
            break;
        }
        archivedMutatedMap_.erase(victimHot->key);
        static_cast<void>(archivedMutatedSlots_.erase(victimHandle));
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
        .lastAdvancedPhysicalSeconds = coldSlot.lastAdvancedPhysicalSeconds,
        .lastAdvancedQuantumIndex = coldSlot.lastAdvancedQuantumIndex,
        .catalog = sourceTile.catalog,
        .volume = sourceTile.volume,
    };
    archived.volume.spans.shrink_to_fit();
    archived.volume.columnSpanOffsets.shrink_to_fit();
    const StratifiedMatterVolumeTileKey archivedKey = archived.key;
    const ArchivedTileSlotHot archivedHot{.key = archivedKey, .active = archived.active};
    const ArchivedTileHandle archivedHandle =
        archivedMutatedSlots_.emplaceMostRecentlyUsed(archivedHot, std::move(archived));
    try {
        archivedMutatedMap_.emplace(archivedKey, archivedHandle);
    } catch (...) {
        static_cast<void>(archivedMutatedSlots_.erase(archivedHandle));
        throw;
    }
}

std::shared_ptr<StratifiedMatterVolumeTile> StratifiedMatterVolumeTileCache::takeArchivedTileLocked(
    const StratifiedMatterVolumeTileKey& tileKey) {
    const auto iterator = archivedMutatedMap_.find(tileKey);
    if (iterator == archivedMutatedMap_.end()) {
        return nullptr;
    }
    auto extracted = archivedMutatedSlots_.eraseAndExtract(iterator->second);
    archivedMutatedMap_.erase(iterator);
    if (!extracted.has_value()) {
        return nullptr;
    }
    ArchivedStratifiedMatterVolumeTile& archived = extracted->cold;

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
    const ResidentTileSlotHot* hotSlot =
        iterator != indexMap_.end() ? residentSlots_.findHot(iterator->second) : nullptr;
    if (hotSlot == nullptr || hotSlot->tilePointer != expectedSnapshot) {
        return false;
    }
    const ResidentTileSlotCold* coldSlot = residentSlots_.findCold(iterator->second);
    if (coldSlot == nullptr || !coldSlot->tile) {
        return false;
    }
    const StratifiedMatterVolumeTile& sourceTile = *coldSlot->tile;
    const std::uint64_t committedQuantumIndex = nextQuantumIndex.value_or(coldSlot->lastAdvancedQuantumIndex);
    const double committedPhysicalSeconds = nextPhysicalSeconds.value_or(coldSlot->lastAdvancedPhysicalSeconds);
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
    const ResidentTileSlotHot* hotSlot =
        iterator != indexMap_.end() ? residentSlots_.findHot(iterator->second) : nullptr;
    if (hotSlot == nullptr || hotSlot->tilePointer != expectedSnapshot) {
        return false;
    }
    ResidentTileSlotCold* coldSlot = residentSlots_.findCold(iterator->second);
    if (coldSlot == nullptr) {
        return false;
    }
    if (nextQuantumIndex >= coldSlot->lastAdvancedQuantumIndex) {
        coldSlot->lastAdvancedQuantumIndex = nextQuantumIndex;
        coldSlot->lastAdvancedPhysicalSeconds = nextPhysicalSeconds;
    }
    return true;
}

bool StratifiedMatterVolumeTileCache::restoreArchivedExplicitTilesCoveringDirection(const glm::dvec3& unitDirection) {
    const std::lock_guard lock{mutex_};
    if (archivedMutatedSlots_.empty()) {
        return false;
    }
    std::vector<StratifiedMatterVolumeTileKey> matchingKeys{};
    const std::span<const ArchivedTileSlotHot> archivedHotSlots = archivedMutatedSlots_.hotSpan();
    for (std::size_t denseIndex = 0U; denseIndex < archivedHotSlots.size(); ++denseIndex) {
        const ArchivedTileSlotHot& archivedHot = archivedHotSlots[denseIndex];
        if (!archivedHot.active || archivedHot.key.cubeFaceIndex != explicitStratifiedTileCubeFaceIndex) {
            continue;
        }
        const ArchivedStratifiedMatterVolumeTile& archived = archivedMutatedSlots_.coldAtDenseIndex(denseIndex);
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
            matchingKeys.push_back(archivedHot.key);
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
