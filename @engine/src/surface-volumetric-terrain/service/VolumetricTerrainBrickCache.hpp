#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <list>
#include <memory>
#include <mutex>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain {

// Thread-safe LRU cache for sparse 16x16x16 3D volumetric terrain bricks with automatic invalidation on planet matter
// revision, crustal surface revision, or chart-frame reanchoring, plus progressive per-frame worker-queue baking.
class VolumetricTerrainBrickCache final {
  public:
    explicit VolumetricTerrainBrickCache(std::size_t maximumResidentBricks = volumetricCacheMaximumResidentBricks);

    VolumetricTerrainBrickCache(const VolumetricTerrainBrickCache&) = delete;
    VolumetricTerrainBrickCache& operator=(const VolumetricTerrainBrickCache&) = delete;

    void invalidate() noexcept;
    [[nodiscard]] std::size_t residentBrickCount() const noexcept;
    [[nodiscard]] std::size_t capacity() const noexcept;

    [[nodiscard]] std::shared_ptr<const VolumetricTerrainBrickMesh> findResidentBrick(
        const VolumetricTerrainBrickKey& brickKey) const;

    [[nodiscard]] std::vector<VolumetricTerrainBrickKey> synchronizeRevision(
        const surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
        const VolumetricTerrainCacheRevision& cacheRevision, const surfaceExplorer::SurfaceRelief* liveRelief = nullptr,
        bool* fullCacheClearedOut = nullptr,
        std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>>* evictedMeshesOut = nullptr);

    [[nodiscard]] std::shared_ptr<const VolumetricTerrainBrickMesh> acquireBrickSynchronously(
        const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
        double radiusMeters, const VolumetricTerrainCacheRevision& cacheRevision,
        const VolumetricTerrainBrickKey& brickKey, const surfaceExplorer::SurfaceRelief* liveRelief = nullptr);

    [[nodiscard]] std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>> requestVisibleBricks(
        const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
        double radiusMeters, const VolumetricTerrainCacheRevision& revision,
        std::span<const VolumetricTerrainBrickKey> requestedKeys, core::WorkQueue* workQueue = nullptr,
        std::uint32_t maximumBuildsPerCall = volumetricMaximumAsynchronousBuildsPerFrame,
        std::size_t* remainingUnbuiltCountOut = nullptr, const surfaceExplorer::SurfaceRelief* liveRelief = nullptr,
        bool geometryOnlyForCollision = false, bool ensureNearFieldStratifiedTiles = true);

  private:
    struct FrameSignature {
        VolumetricTerrainCacheRevision revision{};
        glm::dvec3 chartUp{};
        glm::dvec3 chartEast{};
        double radiusMeters = 0.0;
        bool initialized = false;

        [[nodiscard]] bool matches(const VolumetricTerrainCacheRevision& candidateRevision,
                                   const surfaceExplorer::SurfaceExplorer& explorer,
                                   double candidateRadiusMeters) const noexcept {
            return initialized && revision == candidateRevision && chartUp == explorer.up &&
                   chartEast == explorer.east && radiusMeters == candidateRadiusMeters;
        }
    };

    struct CacheSlot {
        VolumetricTerrainBrickKey key{};
        std::shared_ptr<const VolumetricTerrainBrickMesh> mesh;
        std::uint8_t liveOverlayMask = 0U;
        bool hasPlanetaryConsolidatedSeaIce = false;
    };

    using SlotList = std::list<CacheSlot>;

    std::uint64_t synchronizeFrameLocked(
        const VolumetricTerrainCacheRevision& cacheRevision, const surfaceExplorer::SurfaceExplorer& explorer,
        double radiusMeters, const surfaceExplorer::SurfaceRelief* liveRelief,
        std::vector<VolumetricTerrainBrickKey>* evictedKeysOut = nullptr, bool* fullCacheClearedOut = nullptr,
        std::vector<std::shared_ptr<const VolumetricTerrainBrickMesh>>* evictedMeshesOut = nullptr);
    void storeBrickLocked(const VolumetricTerrainBrickKey& brickKey,
                          std::shared_ptr<const VolumetricTerrainBrickMesh> brickMesh, std::uint8_t liveOverlayMask,
                          bool hasPlanetaryConsolidatedSeaIce);

    std::size_t maximumResidentBricks_ = volumetricCacheMaximumResidentBricks;
    mutable std::mutex mutex_;
    FrameSignature activeFrame_{};
    std::uint64_t generationCounter_ = 1U;
    SlotList recencyList_;
    std::unordered_map<VolumetricTerrainBrickKey, SlotList::iterator, VolumetricTerrainBrickKeyHash> indexMap_;
};

} // namespace derivean::engine::surfaceVolumetricTerrain
