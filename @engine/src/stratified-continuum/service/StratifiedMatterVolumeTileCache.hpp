#pragma once

#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/InternalStratifiedMutationFootprintOverlap.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTileKey.hpp"
#include "stratified-continuum/schema/StratifiedTileDirtyBounds.hpp"
#include "stratified-continuum/schema/StratifiedTileOverlapSet.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <list>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

// Thread-safe LRU cache owning compiled and mutable planet-anchored StratifiedMatterVolume tiles.
// Allows live continuum evolution (#575) and compiled #573 relief tiles to share one authoritative 3D matter store
// while bumping mutationRevision() for selective volumetric brick and Jolt collision invalidation.
class StratifiedMatterVolumeTileCache final {
  public:
    explicit StratifiedMatterVolumeTileCache(std::size_t maximumResidentTiles = 32U,
                                             double defaultTileEdgeMeters = 128.0);

    StratifiedMatterVolumeTileCache(const StratifiedMatterVolumeTileCache&) = delete;
    StratifiedMatterVolumeTileCache& operator=(const StratifiedMatterVolumeTileCache&) = delete;

    [[nodiscard]] std::shared_ptr<const StratifiedMatterVolumeTile> acquireOrCompileTile(
        const surfaceExplorer::PlanetarySurfaceRelief& planetary, const glm::dvec3& unitDirection,
        double planetRadiusMeters, const StratifiedTileCompilationParameters& parameters = {});

    void registerMutableTile(std::shared_ptr<StratifiedMatterVolumeTile> tile);

    [[nodiscard]] bool mutateResidentTile(const StratifiedMatterVolumeTileKey& tileKey,
                                          const std::function<void(StratifiedMatterVolumeTile&)>& mutator);

    [[nodiscard]] bool mutateResidentTileWithDirtyBounds(
        const StratifiedMatterVolumeTileKey& tileKey,
        const std::function<bool(StratifiedMatterVolumeTile&, StratifiedTileDirtyBounds&)>& mutator);

    [[nodiscard]] bool tryCommitSteppedVolumeFromSnapshot(const StratifiedMatterVolumeTileKey& tileKey,
                                                          const StratifiedMatterVolumeTile* expectedSnapshot,
                                                          StratifiedMatterVolume&& nextVolume,
                                                          const StratifiedTileDirtyBounds& dirtyBounds);

    [[nodiscard]] bool isResidentTileSnapshotCurrent(const StratifiedMatterVolumeTileKey& tileKey,
                                                     const StratifiedMatterVolumeTile* expectedSnapshot) const noexcept;

    [[nodiscard]] bool hasLocalizedDirtyMutationOverlap(std::uint64_t previousRevision, const glm::dvec3& chartEast,
                                                        const glm::dvec3& chartUp, const glm::dvec3& chartSouth,
                                                        double radiusMeters, glm::dvec2 minimumChartMeters,
                                                        glm::dvec2 maximumChartMeters, double minimumElevationMeters,
                                                        double maximumElevationMeters) const noexcept;

    [[nodiscard]] std::shared_ptr<const StratifiedMatterVolumeTile> findResidentTileCoveringDirection(
        const glm::dvec3& unitDirection) const;

    [[nodiscard]] StratifiedTileOverlapSet collectResidentTilesCoveringDirection(const glm::dvec3& unitDirection) const;

    [[nodiscard]] bool hasExplicitResidentTileCoveringDirection(const glm::dvec3& unitDirection) const;

    [[nodiscard]] std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>>
    collectResidentTilesOverlappingChartBounds(const glm::dvec3& chartEast, const glm::dvec3& chartUp,
                                               const glm::dvec3& chartSouth, double radiusMeters,
                                               glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) const;

    [[nodiscard]] bool containsTileKey(const StratifiedMatterVolumeTileKey& tileKey) const noexcept;
    [[nodiscard]] bool hasAnyResidentActiveTile() const noexcept;
    [[nodiscard]] std::size_t residentTileCount() const noexcept;
    [[nodiscard]] std::uint64_t mutationRevision() const noexcept;
    [[nodiscard]] double maximumResidentElevationMeters() const noexcept;
    [[nodiscard]] double computeChartBoundsVerticalExpansionMeters(
        const glm::dvec3& chartEast, const glm::dvec3& chartUp, const glm::dvec3& chartSouth, double radiusMeters,
        glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters, double referenceMinimumBedMeters,
        double referenceMaximumBedMeters) const noexcept;

    void clear() noexcept;

  private:
    struct CacheSlot {
        StratifiedMatterVolumeTileKey key{};
        std::shared_ptr<StratifiedMatterVolumeTile> tile;
    };

    using SlotList = std::list<CacheSlot>;

    [[nodiscard]] bool storeTileLocked(std::shared_ptr<StratifiedMatterVolumeTile> tile);
    void publishMutatedTileLocked(SlotList::iterator slotIterator,
                                  std::shared_ptr<StratifiedMatterVolumeTile> updatedTile,
                                  const StratifiedTileDirtyBounds& dirtyBounds);
    void refreshAggregateBoundsLocked() noexcept;

    std::size_t maximumResidentTiles_ = 32U;
    double defaultTileEdgeMeters_ = 128.0;
    mutable std::mutex mutex_;
    SlotList recencyList_;
    std::unordered_map<StratifiedMatterVolumeTileKey, SlotList::iterator, StratifiedMatterVolumeTileKeyHash> indexMap_;
    StratifiedMutationFootprintHistory mutationFootprintHistory_{};
    std::atomic<std::uint64_t> mutationRevision_{0U};
    std::atomic<bool> hasActiveTile_{false};
    std::atomic<double> maximumElevationMeters_{-1.0e9};
};

} // namespace derivean::engine::stratifiedContinuum
