#include "stratified-continuum/service/StratifiedMatterVolumeTileCache.hpp"

#include "stratified-continuum/fn/EvaluateStratifiedMatterVolumeTile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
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
    bool evictedActiveTile = false;
    while (indexMap_.size() >= maximumResidentTiles_ && !recencyList_.empty()) {
        if (recencyList_.back().tile && recencyList_.back().tile->active) {
            evictedActiveTile = true;
        }
        indexMap_.erase(recencyList_.back().key);
        recencyList_.pop_back();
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
            mutationRevision_.fetch_add(1U, std::memory_order_acq_rel);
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
    mutationRevision_.fetch_add(1U, std::memory_order_acq_rel);
}

bool StratifiedMatterVolumeTileCache::mutateResidentTile(
    const StratifiedMatterVolumeTileKey& tileKey, const std::function<void(StratifiedMatterVolumeTile&)>& mutator) {
    if (!mutator) {
        return false;
    }
    const std::lock_guard lock{mutex_};
    const auto iterator = indexMap_.find(tileKey);
    if (iterator == indexMap_.end() || !iterator->second->tile) {
        return false;
    }
    // Copy-on-write snapshot so concurrent readers holding std::shared_ptr<const StratifiedMatterVolumeTile> stay
    // race-free under TSan while live mutations publish atomically.
    auto updatedTile = std::make_shared<StratifiedMatterVolumeTile>(*iterator->second->tile);
    mutator(*updatedTile);
    refreshStratifiedTileEnvelope(*updatedTile);
    ++updatedTile->tileRevision;
    iterator->second->tile = std::move(updatedTile);
    recencyList_.splice(recencyList_.begin(), recencyList_, iterator->second);
    refreshAggregateBoundsLocked();
    mutationRevision_.fetch_add(1U, std::memory_order_acq_rel);
    return true;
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
    const std::lock_guard lock{mutex_};
    for (const CacheSlot& slot : recencyList_) {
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
        } else if (blendWeight <= weights[maximumOverlappingStratifiedTiles - 1U]) {
            continue;
        } else {
            insertSlot = maximumOverlappingStratifiedTiles - 1U;
        }
        for (; insertSlot > 0U && blendWeight > weights[insertSlot - 1U]; --insertSlot) {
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
    for (const CacheSlot& slot : recencyList_) {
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
    for (const CacheSlot& slot : recencyList_) {
        if (slot.tile && slot.tile->active &&
            chartBoundsOverlapStratifiedTile(*slot.tile, chartEast, chartUp, chartSouth, radiusMeters,
                                             minimumChartMeters, maximumChartMeters)) {
            overlapping.push_back(slot.tile);
        }
    }
    return overlapping;
}

bool StratifiedMatterVolumeTileCache::containsTileKey(const StratifiedMatterVolumeTileKey& tileKey) const noexcept {
    const std::lock_guard lock{mutex_};
    return indexMap_.contains(tileKey);
}

bool StratifiedMatterVolumeTileCache::hasAnyResidentActiveTile() const noexcept {
    return hasActiveTile_.load(std::memory_order_acquire);
}

std::size_t StratifiedMatterVolumeTileCache::residentTileCount() const noexcept {
    const std::lock_guard lock{mutex_};
    return indexMap_.size();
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
    for (const CacheSlot& slot : recencyList_) {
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

void StratifiedMatterVolumeTileCache::clear() noexcept {
    const std::lock_guard lock{mutex_};
    indexMap_.clear();
    recencyList_.clear();
    refreshAggregateBoundsLocked();
    mutationRevision_.fetch_add(1U, std::memory_order_acq_rel);
}

} // namespace derivean::engine::stratifiedContinuum
