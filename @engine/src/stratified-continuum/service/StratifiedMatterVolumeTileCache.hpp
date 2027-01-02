#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"
#include "slot-map/schema/LeastRecentlyUsedSplitSlotMap.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/CompileRegionalStratifiedMatterVolume.hpp"
#include "stratified-continuum/fn/InternalStratifiedMutationFootprintOverlap.hpp"
#include "stratified-continuum/schema/ArchivedStratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTile.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolumeTileKey.hpp"
#include "stratified-continuum/schema/StratifiedTileDirtyBounds.hpp"
#include "stratified-continuum/schema/StratifiedTileOverlapSet.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <mutex>
#include <optional>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

// Thread-safe bounded LRU cache owning compiled and mutable planet-anchored StratifiedMatterVolume tiles,
// backed by hot/cold split generational SlotMaps so active bounds scans, clean-first eviction, and archived
// explicit-tile filtering stay in compact hot cache lines without touching cold timestamps or full RLE volumes.
class alignas(concurrency::cacheLineAlignmentBytes) StratifiedMatterVolumeTileCache final {
  public:
    struct ResidentStratifiedTileTag {};

    using ResidentTileHandle = slotMap::SlotHandle<ResidentStratifiedTileTag>;

    struct ResidentTileSlotHot {
        const StratifiedMatterVolumeTile* tilePointer = nullptr;
        double maximumElevationMeters = -1.0e9;
        StratifiedMatterVolumeTileKey key{};
        bool active = false;
        bool hasLiveMutation = false;
    };

    struct ResidentTileSlotCold {
        std::shared_ptr<StratifiedMatterVolumeTile> tile;
        double lastAdvancedPhysicalSeconds = 0.0;
        std::uint64_t lastAdvancedQuantumIndex = 0U;
    };

    struct ArchivedTileSlotHot {
        StratifiedMatterVolumeTileKey key{};
        bool active = false;
    };

    static_assert(sizeof(ResidentTileSlotHot) == 32U);
    static_assert(sizeof(ArchivedTileSlotHot) == 16U);

    explicit StratifiedMatterVolumeTileCache(
        std::size_t maximumResidentTiles = 32U, double defaultTileEdgeMeters = 128.0,
        std::size_t maximumArchivedMutatedTiles = defaultMaximumArchivedMutatedTiles);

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
                                                          const StratifiedTileDirtyBounds& dirtyBounds,
                                                          std::optional<std::uint64_t> nextQuantumIndex = std::nullopt,
                                                          std::optional<double> nextPhysicalSeconds = std::nullopt);

    [[nodiscard]] bool tryAdvanceCleanTileTimestampFromSnapshot(const StratifiedMatterVolumeTileKey& tileKey,
                                                                const StratifiedMatterVolumeTile* expectedSnapshot,
                                                                std::uint64_t nextQuantumIndex,
                                                                double nextPhysicalSeconds) noexcept;

    [[nodiscard]] bool restoreArchivedExplicitTilesCoveringDirection(const glm::dvec3& unitDirection);

    [[nodiscard]] bool isResidentTileSnapshotCurrent(const StratifiedMatterVolumeTileKey& tileKey,
                                                     const StratifiedMatterVolumeTile* expectedSnapshot) const noexcept;

    [[nodiscard]] bool hasLocalizedDirtyMutationOverlap(std::uint64_t previousRevision, const glm::dvec3& chartEast,
                                                        const glm::dvec3& chartUp, const glm::dvec3& chartSouth,
                                                        double radiusMeters, glm::dvec2 minimumChartMeters,
                                                        glm::dvec2 maximumChartMeters, double minimumElevationMeters,
                                                        double maximumElevationMeters) const noexcept;

    [[nodiscard]] ResidentTileHandle findResidentTileHandleByKey(
        const StratifiedMatterVolumeTileKey& tileKey) const noexcept;

    [[nodiscard]] std::shared_ptr<const StratifiedMatterVolumeTile> findResidentTileByHandle(
        ResidentTileHandle handle) const;

    [[nodiscard]] std::shared_ptr<const StratifiedMatterVolumeTile> findResidentTileByKey(
        const StratifiedMatterVolumeTileKey& tileKey) const;

    [[nodiscard]] std::shared_ptr<const StratifiedMatterVolumeTile> findResidentTileCoveringDirection(
        const glm::dvec3& unitDirection) const;

    [[nodiscard]] StratifiedTileOverlapSet collectResidentTilesCoveringDirection(const glm::dvec3& unitDirection) const;

    [[nodiscard]] bool hasExplicitResidentTileCoveringDirection(const glm::dvec3& unitDirection) const;

    [[nodiscard]] std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>>
    collectResidentTilesOverlappingChartBounds(const glm::dvec3& chartEast, const glm::dvec3& chartUp,
                                               const glm::dvec3& chartSouth, double radiusMeters,
                                               glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters) const;

    [[nodiscard]] bool containsTileKey(const StratifiedMatterVolumeTileKey& tileKey) const noexcept;
    [[nodiscard]] bool containsArchivedTileKey(const StratifiedMatterVolumeTileKey& tileKey) const noexcept;
    [[nodiscard]] bool hasAnyResidentActiveTile() const noexcept;
    [[nodiscard]] std::size_t residentTileCount() const noexcept;
    [[nodiscard]] std::size_t archivedMutatedTileCount() const noexcept;
    [[nodiscard]] std::size_t maximumResidentTiles() const noexcept;
    [[nodiscard]] std::uint64_t queryTileLastAdvancedQuantum(
        const StratifiedMatterVolumeTileKey& tileKey) const noexcept;
    [[nodiscard]] double queryTileLastAdvancedPhysicalSeconds(
        const StratifiedMatterVolumeTileKey& tileKey) const noexcept;
    [[nodiscard]] std::uint64_t mutationRevision() const noexcept;
    [[nodiscard]] double maximumResidentElevationMeters() const noexcept;
    [[nodiscard]] double computeChartBoundsVerticalExpansionMeters(
        const glm::dvec3& chartEast, const glm::dvec3& chartUp, const glm::dvec3& chartSouth, double radiusMeters,
        glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters, double referenceMinimumBedMeters,
        double referenceMaximumBedMeters) const noexcept;

    void clear() noexcept;

  private:
    struct ArchivedStratifiedTileTag {};

    using ArchivedTileHandle = slotMap::SlotHandle<ArchivedStratifiedTileTag>;

    [[nodiscard]] bool storeTileLocked(
        std::shared_ptr<StratifiedMatterVolumeTile> tile,
        std::vector<std::shared_ptr<const StratifiedMatterVolumeTile>>* displacedActiveTilesOut = nullptr);
    void recordLocalizedTileSetMutationLocked(
        std::span<const std::shared_ptr<const StratifiedMatterVolumeTile>> affectedTiles) noexcept;
    [[nodiscard]] std::shared_ptr<StratifiedMatterVolumeTile> restoreArchivedTileAndRecordMutationLocked(
        const StratifiedMatterVolumeTileKey& tileKey);
    void archiveMutatedSlotLocked(const ResidentTileSlotCold& coldSlot);
    [[nodiscard]] std::shared_ptr<StratifiedMatterVolumeTile> takeArchivedTileLocked(
        const StratifiedMatterVolumeTileKey& tileKey);
    void publishMutatedTileLocked(ResidentTileHandle slotHandle,
                                  std::shared_ptr<StratifiedMatterVolumeTile> updatedTile,
                                  const StratifiedTileDirtyBounds& dirtyBounds);
    void refreshAggregateBoundsLocked() noexcept;

    std::size_t maximumResidentTiles_ = 32U;
    double defaultTileEdgeMeters_ = 128.0;
    std::size_t maximumArchivedMutatedTiles_ = defaultMaximumArchivedMutatedTiles;
    alignas(concurrency::cacheLineAlignmentBytes) mutable std::mutex mutex_;
    slotMap::LeastRecentlyUsedSplitSlotMap<ResidentTileSlotHot, ResidentTileSlotCold, ResidentStratifiedTileTag>
        residentSlots_{};
    std::unordered_map<StratifiedMatterVolumeTileKey, ResidentTileHandle, StratifiedMatterVolumeTileKeyHash>
        indexMap_{};
    slotMap::LeastRecentlyUsedSplitSlotMap<ArchivedTileSlotHot, ArchivedStratifiedMatterVolumeTile,
                                           ArchivedStratifiedTileTag>
        archivedMutatedSlots_{};
    std::unordered_map<StratifiedMatterVolumeTileKey, ArchivedTileHandle, StratifiedMatterVolumeTileKeyHash>
        archivedMutatedMap_{};
    StratifiedMutationFootprintHistory mutationFootprintHistory_{};

    // Lock-free reader-polled aggregate summaries isolated from mutex_ traffic on a dedicated 128-byte cache line.
    alignas(concurrency::cacheLineAlignmentBytes) std::atomic<std::uint64_t> mutationRevision_{0U};
    std::atomic<bool> hasActiveTile_{false};
    std::atomic<double> maximumElevationMeters_{-1.0e9};
};

} // namespace derivean::engine::stratifiedContinuum
