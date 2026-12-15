#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/DynamicFlowAnchorIdentity.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheIdentity.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

class SurfaceChunkGeometryCache {
  public:
    SurfaceChunkGeometryCache() = default;

    void clear() noexcept;

    void synchronizeBaseIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                 const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

    void beginFrame() noexcept {
        ++frameCounter_;
    }

    void resolveStaticChunks(std::span<const glm::vec4> staticChunks,
                             const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                             const engine::surfaceExplorer::SurfaceRelief* relief, core::WorkQueue* workQueue,
                             std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut,
                             std::size_t& remeshedCountOut);

    void resolveDynamicChunks(std::span<const glm::vec4> dynamicCandidates,
                              const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                              const engine::surfaceExplorer::SurfaceRelief& relief,
                              const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                              core::WorkQueue* workQueue, std::vector<glm::vec4>& staticFallbackChunksOut,
                              std::vector<CachedSurfaceChunkGeometry>& dynamicBakedStorage,
                              std::vector<const CachedSurfaceChunkGeometry*>& resolvedDynamicEntriesOut,
                              std::size_t& remeshedDynamicCountOut, bool& dynamicGeometryChangedOut);

    [[nodiscard]] std::uint64_t cacheEpoch() const noexcept {
        return cacheEpoch_;
    }

    [[nodiscard]] std::size_t totalCachedStaticChunkCount() const noexcept {
        return staticEntries_.size();
    }

  private:
    void evictStaticEntriesIfNeeded();
    void evictDynamicBasesIfNeeded();

    SurfaceChunkCacheIdentity baseIdentity_{};
    bool hasBaseIdentity_ = false;
    DynamicFlowAnchorIdentity flowAnchorIdentity_{};
    bool hasFlowAnchorIdentity_ = false;
    std::uint64_t cacheEpoch_ = 0U;
    std::uint64_t frameCounter_ = 0U;
    std::size_t totalStaticEstimatedBytes_ = 0U;
    std::uint64_t lastDynamicPatchRevision_ = 0U;
    bool hasDynamicBaked_ = false;
    std::vector<SurfaceChunkCacheKey> lastDynamicKeys_;

    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash> staticEntries_;
    std::unordered_map<SurfaceChunkCacheKey, CachedDynamicChunkBase, SurfaceChunkCacheKeyHash> dynamicBases_;
};

} // namespace derivean::render::world
