#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-rock-formations/constant/RockFormationConstants.hpp"
#include "surface-rock-formations/schema/RockFormationTileKey.hpp"
#include "surface-rock-formations/schema/RockFormationTileMesh.hpp"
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

namespace derivean::engine::surfaceRockFormations {

// Thread-safe LRU cache for authoritative 16 m x 16 m dual-contoured rock-formation tile meshes. Supports both
// synchronous acquisition (for Jolt collision and deterministic captures) and progressive frame-budgeted parallel
// streaming on core::WorkQueue, with automatic invalidation on planet revision or chart-frame rebasing.
class RockFormationMeshCache final {
  public:
    explicit RockFormationMeshCache(std::size_t maximumResidentTiles = rockFormationCacheMaximumResidentTiles);

    RockFormationMeshCache(const RockFormationMeshCache&) = delete;
    RockFormationMeshCache& operator=(const RockFormationMeshCache&) = delete;

    void invalidate() noexcept;
    [[nodiscard]] std::size_t residentTileCount() const noexcept;
    [[nodiscard]] std::size_t capacity() const noexcept;

    [[nodiscard]] std::shared_ptr<const RockFormationTileMesh> findResidentTile(
        const RockFormationTileKey& tileKey) const;

    [[nodiscard]] std::shared_ptr<const RockFormationTileMesh> acquireTileSynchronously(
        const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
        double radiusMeters, const RockFormationTileKey& tileKey);

    [[nodiscard]] std::vector<std::shared_ptr<const RockFormationTileMesh>> requestVisibleTiles(
        const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
        double radiusMeters, std::uint64_t planetRevision, std::span<const RockFormationTileKey> requestedTiles,
        core::WorkQueue* workerQueue = nullptr,
        std::uint32_t maximumNewBuildsThisFrame = rockFormationMaximumAsynchronousBuildsPerFrame,
        std::size_t* remainingUnbuiltCountOut = nullptr);

  private:
    struct ChartFrameIdentity {
        std::uint64_t planetRevision = 0U;
        glm::dvec3 chartUp{};
        glm::dvec3 chartEast{};
        double radiusMeters = 0.0;
        bool initialized = false;

        [[nodiscard]] bool matches(std::uint64_t revision, const surfaceExplorer::SurfaceExplorer& explorer,
                                   double radius) const noexcept {
            return initialized && planetRevision == revision && chartUp == explorer.up && chartEast == explorer.east &&
                   radiusMeters == radius;
        }
    };

    struct CacheEntry {
        RockFormationTileKey key{};
        std::shared_ptr<const RockFormationTileMesh> mesh;
    };

    using EntryList = std::list<CacheEntry>;

    std::uint64_t ensureChartFrameLocked(std::uint64_t planetRevision, const surfaceExplorer::SurfaceExplorer& explorer,
                                         double radiusMeters) noexcept;
    void insertLocked(const RockFormationTileKey& tileKey, std::shared_ptr<const RockFormationTileMesh> mesh);

    std::size_t maximumResidentTiles_ = rockFormationCacheMaximumResidentTiles;
    mutable std::mutex mutex_;
    ChartFrameIdentity frameIdentity_{};
    std::uint64_t frameGeneration_ = 1U;
    EntryList leastRecentlyUsedEntries_;
    std::unordered_map<RockFormationTileKey, EntryList::iterator, RockFormationTileKeyHash> keyLookup_;
};

} // namespace derivean::engine::surfaceRockFormations
