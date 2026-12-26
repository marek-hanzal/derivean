#pragma once

#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/schema/SurfaceClutterTileData.hpp"
#include "surface-clutter/schema/SurfaceClutterTileKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <list>
#include <memory>
#include <mutex>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::engine::surfaceClutter {

// Thread-safe least-recently-used tile cache for physically-grounded surface clutter tiles with optional WorkQueue
// background generation and bounded per-frame build budget (mirrors RockFormationMeshCache ownership).
class SurfaceClutterTileCache final {
  public:
    explicit SurfaceClutterTileCache(std::size_t maximumResidentTiles = surfaceClutterCacheMaximumResidentTiles);

    SurfaceClutterTileCache(const SurfaceClutterTileCache&) = delete;
    SurfaceClutterTileCache& operator=(const SurfaceClutterTileCache&) = delete;

    void invalidate() noexcept;

    [[nodiscard]] std::size_t capacity() const noexcept {
        return maximumResidentTiles_;
    }

    [[nodiscard]] std::size_t residentTileCount() const noexcept;

    [[nodiscard]] bool containsTile(const SurfaceClutterTileKey& key, std::uint64_t revision) const noexcept;

    [[nodiscard]] std::shared_ptr<const SurfaceClutterTileData> acquireTileSynchronously(
        const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief& relief,
        double radiusMeters, const SurfaceClutterTileKey& key);

    [[nodiscard]] std::vector<std::shared_ptr<const SurfaceClutterTileData>> requestVisibleTiles(
        const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::SurfaceRelief& relief,
        double radiusMeters, std::uint64_t revision, std::span<const SurfaceClutterTileKey> requestedKeys,
        core::WorkQueue* workQueue, std::uint32_t maximumBuildsPerCall,
        std::size_t* remainingUnbuiltCountOut = nullptr);

  private:
    struct ChartFrameIdentity {
        std::uint64_t revision = 0U;
        std::uint64_t planetSeed = 0U;
        glm::dvec3 chartUp{};
        glm::dvec3 chartEast{};
        double radiusMeters = 0.0;
        bool initialized = false;

        [[nodiscard]] bool matches(std::uint64_t observedRevision, std::uint64_t observedPlanetSeed,
                                   const surfaceExplorer::SurfaceExplorer& explorer, double radius) const noexcept {
            return initialized && revision == observedRevision && planetSeed == observedPlanetSeed &&
                   chartUp == explorer.up && chartEast == explorer.east && radiusMeters == radius;
        }
    };

    struct Entry {
        SurfaceClutterTileKey key{};
        std::uint64_t revision = 0U;
        std::shared_ptr<const SurfaceClutterTileData> tileData;
        std::list<SurfaceClutterTileKey>::iterator leastRecentlyUsedIterator;
    };

    std::uint64_t ensureChartFrameLocked(std::uint64_t revision, std::uint64_t planetSeed,
                                         const surfaceExplorer::SurfaceExplorer& explorer,
                                         double radiusMeters) noexcept;
    void insertLocked(const SurfaceClutterTileKey& normalizedKey, std::uint64_t revision,
                      std::shared_ptr<const SurfaceClutterTileData> tileData);
    void evictExcessEntriesLocked() noexcept;

    std::size_t maximumResidentTiles_ = surfaceClutterCacheMaximumResidentTiles;
    mutable std::mutex mutex_;
    ChartFrameIdentity frameIdentity_{};
    std::uint64_t frameGeneration_ = 1U;
    std::list<SurfaceClutterTileKey> leastRecentlyUsedEntries_;
    std::unordered_map<SurfaceClutterTileKey, Entry, SurfaceClutterTileKeyHash> entries_;
};

} // namespace derivean::engine::surfaceClutter
