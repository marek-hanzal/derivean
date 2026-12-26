#pragma once

#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/schema/SurfaceClutterTileData.hpp"
#include "surface-clutter/schema/SurfaceClutterTileKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <list>
#include <memory>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::engine::surfaceClutter {

// Deterministic LRU tile cache for physically-grounded surface clutter tiles with optional WorkQueue background
// generation and bounded per-frame build budget (mirrors RockFormationMeshCache ownership).
class SurfaceClutterTileCache final {
  public:
    explicit SurfaceClutterTileCache(std::size_t maximumResidentTiles = surfaceClutterCacheMaximumResidentTiles);

    void invalidate() noexcept;

    [[nodiscard]] std::size_t capacity() const noexcept {
        return maximumResidentTiles_;
    }

    [[nodiscard]] std::size_t residentTileCount() const noexcept {
        return entries_.size();
    }

    [[nodiscard]] bool containsTile(const SurfaceClutterTileKey& key, std::uint64_t revision) const noexcept;

    [[nodiscard]] std::shared_ptr<const SurfaceClutterTileData> acquireTileSynchronously(
        const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
        double radiusMeters, const SurfaceClutterTileKey& key);

    [[nodiscard]] std::vector<std::shared_ptr<const SurfaceClutterTileData>> requestVisibleTiles(
        const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
        double radiusMeters, std::uint64_t revision, std::span<const SurfaceClutterTileKey> requestedKeys,
        core::WorkQueue* workQueue, std::uint32_t maximumBuildsPerCall,
        std::size_t* remainingUnbuiltCountOut = nullptr);

  private:
    struct Entry {
        SurfaceClutterTileKey key{};
        std::uint64_t revision = 0U;
        std::shared_ptr<const SurfaceClutterTileData> tileData;
        std::list<SurfaceClutterTileKey>::iterator lruIterator;
    };

    void evictExcessEntries() noexcept;

    std::size_t maximumResidentTiles_ = surfaceClutterCacheMaximumResidentTiles;
    std::list<SurfaceClutterTileKey> lruOrder_;
    std::unordered_map<SurfaceClutterTileKey, Entry, SurfaceClutterTileKeyHash> entries_;
};

} // namespace derivean::engine::surfaceClutter
