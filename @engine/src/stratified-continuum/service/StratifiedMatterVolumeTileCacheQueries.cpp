#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include <algorithm>
#include <array>

namespace derivean::engine::stratifiedContinuum {

StratifiedMatterVolumeTileCache::ResidentTileHandle StratifiedMatterVolumeTileCache::findResidentTileHandleByKey(
    const StratifiedMatterVolumeTileKey& tileKey) const noexcept {
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(tileKey);
    return iterator != indexMap_.end() ? iterator->second : ResidentTileHandle{};
}

std::shared_ptr<const StratifiedMatterVolumeTile> StratifiedMatterVolumeTileCache::findResidentTileByHandle(
    ResidentTileHandle handle) const {
    const std::lock_guard lock{mutex_};
    const CacheSlot* slot = residentSlots_.find(handle);
    return slot != nullptr ? slot->tile : nullptr;
}

std::shared_ptr<const StratifiedMatterVolumeTile> StratifiedMatterVolumeTileCache::findResidentTileByKey(
    const StratifiedMatterVolumeTileKey& tileKey) const {
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(tileKey);
    const CacheSlot* slot = iterator != indexMap_.end() ? residentSlots_.find(iterator->second) : nullptr;
    return slot != nullptr ? slot->tile : nullptr;
}

std::shared_ptr<const StratifiedMatterVolumeTile> StratifiedMatterVolumeTileCache::findResidentTileCoveringDirection(
    const glm::dvec3& unitDirection) const {
    const StratifiedTileOverlapSet overlap = collectResidentTilesCoveringDirection(unitDirection);
    return overlap.tileCount > 0U ? overlap.tiles[0U] : nullptr;
}

StratifiedTileOverlapSet StratifiedMatterVolumeTileCache::collectResidentTilesCoveringDirection(
    const glm::dvec3& unitDirection) const {
    StratifiedTileOverlapSet overlap{};
    if (!hasActiveTile_.load(std::memory_order_acquire)) {
        return overlap;
    }
    std::array<double, maximumOverlappingStratifiedTiles> weights{};
    const auto ranksBefore = [](double candidateWeight, const StratifiedMatterVolumeTileKey& candidateKey,
                                double existingWeight, const StratifiedMatterVolumeTileKey& existingKey) noexcept {
        return candidateWeight > existingWeight || (candidateWeight == existingWeight && candidateKey < existingKey);
    };
    const std::lock_guard lock{mutex_};
    for (const CacheSlot& slot : residentSlots_.values()) {
        glm::dvec2 localMeters{0.0, 0.0};
        double blendWeight = 0.0;
        if (!slot.tile || !slot.tile->active ||
            !projectDirectionToStratifiedTileMeters(*slot.tile, unitDirection, localMeters, blendWeight) ||
            blendWeight <= 1.0e-6) {
            continue;
        }
        std::size_t insertSlot = overlap.tileCount;
        if (insertSlot < maximumOverlappingStratifiedTiles) {
            ++overlap.tileCount;
        } else if (!ranksBefore(blendWeight, slot.key, weights[maximumOverlappingStratifiedTiles - 1U],
                                overlap.tiles[maximumOverlappingStratifiedTiles - 1U]->key)) {
            continue;
        } else {
            insertSlot = maximumOverlappingStratifiedTiles - 1U;
        }
        for (; insertSlot > 0U &&
               ranksBefore(blendWeight, slot.key, weights[insertSlot - 1U], overlap.tiles[insertSlot - 1U]->key);
             --insertSlot) {
            overlap.tiles[insertSlot] = overlap.tiles[insertSlot - 1U];
            weights[insertSlot] = weights[insertSlot - 1U];
        }
        overlap.tiles[insertSlot] = slot.tile;
        weights[insertSlot] = blendWeight;
    }
    return overlap;
}

bool StratifiedMatterVolumeTileCache::hasExplicitResidentTileCoveringDirection(const glm::dvec3& unitDirection) const {
    if (!hasActiveTile_.load(std::memory_order_acquire)) {
        return false;
    }
    const std::lock_guard lock{mutex_};
    for (const CacheSlot& slot : residentSlots_.values()) {
        glm::dvec2 localMeters{0.0, 0.0};
        double blendWeight = 0.0;
        if (slot.tile && slot.tile->active && slot.tile->key.cubeFaceIndex == explicitStratifiedTileCubeFaceIndex &&
            projectDirectionToStratifiedTileMeters(*slot.tile, unitDirection, localMeters, blendWeight)) {
            return true;
        }
    }
    return false;
}

std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> StratifiedMatterVolumeTileCache::
    collectResidentTilesOverlappingChartBounds(const glm::dvec3& chartEast, const glm::dvec3& chartUp,
                                               const glm::dvec3& chartSouth, double radiusMeters,
                                               glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) const {
    std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>> overlapping;
    if (!hasActiveTile_.load(std::memory_order_acquire)) {
        return overlapping;
    }
    const std::lock_guard lock{mutex_};
    for (const CacheSlot& slot : residentSlots_.values()) {
        if (slot.tile && slot.tile->active &&
            chartBoundsOverlapStratifiedTile(*slot.tile, chartEast, chartUp, chartSouth, radiusMeters,
                                             minimumChartMeters, maximumChartMeters)) {
            overlapping.push_back(slot.tile);
        }
    }
    return overlapping;
}

bool StratifiedMatterVolumeTileCache::hasLocalizedDirtyMutationOverlap(
    std::uint64_t previousRevision, const glm::dvec3& chartEast, const glm::dvec3& chartUp,
    const glm::dvec3& chartSouth, double radiusMeters, glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters,
    double minimumElevationMeters, double maximumElevationMeters) const noexcept {
    const std::lock_guard lock{mutex_};
    const std::uint64_t currentRevision = mutationRevision_.load(std::memory_order_acquire);
    return mutationFootprintHistory_.overlapsSinceRevision(
        previousRevision, currentRevision, chartEast, chartUp, chartSouth, radiusMeters, minimumChartMeters,
        maximumChartMeters, minimumElevationMeters, maximumElevationMeters);
}

bool StratifiedMatterVolumeTileCache::containsTileKey(const StratifiedMatterVolumeTileKey& tileKey) const noexcept {
    const std::lock_guard lock{mutex_};
    return indexMap_.contains(tileKey);
}

bool StratifiedMatterVolumeTileCache::containsArchivedTileKey(
    const StratifiedMatterVolumeTileKey& tileKey) const noexcept {
    const std::lock_guard lock{mutex_};
    return archivedMutatedMap_.contains(tileKey);
}

bool StratifiedMatterVolumeTileCache::isResidentTileSnapshotCurrent(
    const StratifiedMatterVolumeTileKey& tileKey, const StratifiedMatterVolumeTile* expectedSnapshot) const noexcept {
    if (expectedSnapshot == nullptr) {
        return false;
    }
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(tileKey);
    const CacheSlot* slot = iterator != indexMap_.end() ? residentSlots_.find(iterator->second) : nullptr;
    return slot != nullptr && slot->tile.get() == expectedSnapshot;
}

bool StratifiedMatterVolumeTileCache::hasAnyResidentActiveTile() const noexcept {
    return hasActiveTile_.load(std::memory_order_acquire);
}

std::size_t StratifiedMatterVolumeTileCache::residentTileCount() const noexcept {
    const std::lock_guard lock{mutex_};
    return indexMap_.size();
}

std::size_t StratifiedMatterVolumeTileCache::archivedMutatedTileCount() const noexcept {
    const std::lock_guard lock{mutex_};
    return archivedMutatedMap_.size();
}

std::size_t StratifiedMatterVolumeTileCache::maximumResidentTiles() const noexcept {
    return maximumResidentTiles_;
}

std::uint64_t StratifiedMatterVolumeTileCache::queryTileLastAdvancedQuantum(
    const StratifiedMatterVolumeTileKey& tileKey) const noexcept {
    const std::lock_guard lock{mutex_};
    if (const auto iterator = indexMap_.find(tileKey); iterator != indexMap_.end()) {
        if (const CacheSlot* slot = residentSlots_.find(iterator->second); slot != nullptr) {
            return slot->lastAdvancedQuantumIndex;
        }
    }
    if (const auto archivedIterator = archivedMutatedMap_.find(tileKey);
        archivedIterator != archivedMutatedMap_.end()) {
        if (const ArchivedStratifiedMatterVolumeTile* archived = archivedMutatedSlots_.find(archivedIterator->second);
            archived != nullptr) {
            return archived->lastAdvancedQuantumIndex;
        }
    }
    return 0U;
}

double StratifiedMatterVolumeTileCache::queryTileLastAdvancedPhysicalSeconds(
    const StratifiedMatterVolumeTileKey& tileKey) const noexcept {
    const std::lock_guard lock{mutex_};
    if (const auto iterator = indexMap_.find(tileKey); iterator != indexMap_.end()) {
        if (const CacheSlot* slot = residentSlots_.find(iterator->second); slot != nullptr) {
            return slot->lastAdvancedPhysicalSeconds;
        }
    }
    if (const auto archivedIterator = archivedMutatedMap_.find(tileKey);
        archivedIterator != archivedMutatedMap_.end()) {
        if (const ArchivedStratifiedMatterVolumeTile* archived = archivedMutatedSlots_.find(archivedIterator->second);
            archived != nullptr) {
            return archived->lastAdvancedPhysicalSeconds;
        }
    }
    return 0.0;
}

std::uint64_t StratifiedMatterVolumeTileCache::mutationRevision() const noexcept {
    return mutationRevision_.load(std::memory_order_acquire);
}

double StratifiedMatterVolumeTileCache::maximumResidentElevationMeters() const noexcept {
    return maximumElevationMeters_.load(std::memory_order_acquire);
}

double StratifiedMatterVolumeTileCache::computeChartBoundsVerticalExpansionMeters(
    const glm::dvec3& chartEast, const glm::dvec3& chartUp, const glm::dvec3& chartSouth, double radiusMeters,
    glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters, double referenceMinimumBedMeters,
    double referenceMaximumBedMeters) const noexcept {
    if (!hasActiveTile_.load(std::memory_order_acquire)) {
        return 0.0;
    }
    const std::lock_guard lock{mutex_};
    double expansionMeters = 0.0;
    for (const CacheSlot& slot : residentSlots_.values()) {
        if (!slot.tile || !slot.tile->active ||
            !chartBoundsOverlapStratifiedTile(*slot.tile, chartEast, chartUp, chartSouth, radiusMeters,
                                              minimumChartMeters, maximumChartMeters)) {
            continue;
        }
        const double downwardExtent = std::max(0.0, referenceMinimumBedMeters - slot.tile->minimumElevationMeters);
        const double upwardExtent = std::max(0.0, slot.tile->maximumElevationMeters - referenceMaximumBedMeters);
        expansionMeters = std::max({expansionMeters, downwardExtent + 2.0, upwardExtent + 2.0});
    }
    return expansionMeters;
}

} // namespace derivean::engine::stratifiedContinuum
