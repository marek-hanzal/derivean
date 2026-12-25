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

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

class SurfaceChunkGeometryCache {
  public:
    SurfaceChunkGeometryCache() = default;

    void clear() noexcept;

    void synchronizeBaseIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                 const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;
    void synchronizeLiveBolideCraters(const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                      const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;
    void synchronizeLiveSeismicEdits(const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                     const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

    // Pass non-negative monotonic displayTimeSeconds to drive lockstep temporal cross-fade even while paused.
    // Negative (default) disables temporal cross-fade for instant synchronous replacement checks.
    void beginFrame(double displayTimeSeconds = -1.0, bool allowProgressiveStreaming = false) noexcept {
        ++frameCounter_;
        allowProgressiveStreaming_ = allowProgressiveStreaming && (displayTimeSeconds >= 0.0);
        if (displayTimeSeconds >= 0.0) {
            displayTimeEnabled_ = true;
            currentDisplayTimeSeconds_ =
                staticEntries_.empty() ? displayTimeSeconds : std::max(currentDisplayTimeSeconds_, displayTimeSeconds);
        } else {
            displayTimeEnabled_ = false;
        }
    }

    void resolveStaticChunks(std::span<const glm::vec4> staticChunks,
                             const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                             const engine::surfaceExplorer::SurfaceRelief* relief, core::WorkQueue* workQueue,
                             std::vector<const CachedSurfaceChunkGeometry*>& resolvedEntriesOut,
                             std::size_t& remeshedCountOut, bool* anyTransitionUpdatedOut = nullptr,
                             std::span<const SurfaceChunkCacheKey> activeExternalCutKeys = {});

    void resolveDynamicChunks(std::span<const glm::vec4> dynamicCandidates,
                              const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                              const engine::surfaceExplorer::SurfaceRelief& relief,
                              const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                              core::WorkQueue* workQueue, std::vector<glm::vec4>& staticFallbackChunksOut,
                              std::vector<const CachedSurfaceChunkGeometry*>& resolvedDynamicEntriesOut,
                              std::size_t& remeshedDynamicCountOut, bool& dynamicGeometryChangedOut,
                              std::vector<const CachedSurfaceChunkGeometry*>* resolvedStaticOpaqueEntriesOut = nullptr,
                              bool skipDynamicWaterPass = false);

    void setLandingGeneration(std::uint64_t landingGeneration) noexcept {
        currentLandingGeneration_ = landingGeneration;
    }

    [[nodiscard]] bool matchesCommittedLandingGeneration(std::uint64_t landingGeneration) const noexcept {
        return hasBaseIdentity_ && baseIdentity_.landingGeneration == landingGeneration;
    }

    [[nodiscard]] bool hasPendingProgressiveChunks() const noexcept {
        return !lastStaticFallbackAncestors_.empty() || lastFrameHadDeferredStaticChunks_ ||
               !lastDeferredDynamicKeys_.empty();
    }

    [[nodiscard]] const std::vector<SurfaceChunkCacheKey>& lastStaticFallbackAncestors() const noexcept {
        return lastStaticFallbackAncestors_;
    }

    [[nodiscard]] std::uint64_t cacheEpoch() const noexcept {
        return cacheEpoch_;
    }

    [[nodiscard]] std::size_t totalCachedStaticChunkCount() const noexcept {
        return staticEntries_.size();
    }

    [[nodiscard]] std::size_t activeTransitionCount() const noexcept {
        return activeTransitionKeys_.size();
    }

    [[nodiscard]] std::size_t lastFrameTransitionUpdatedCount() const noexcept {
        return lastFrameTransitionUpdatedCount_;
    }

  private:
    SurfaceChunkCacheIdentity baseIdentity_{};
    bool hasBaseIdentity_ = false;
    DynamicFlowAnchorIdentity flowAnchorIdentity_{};
    bool hasFlowAnchorIdentity_ = false;
    std::uint64_t cacheEpoch_ = 0U;
    std::uint64_t frameCounter_ = 0U;
    double currentDisplayTimeSeconds_ = 0.0;
    bool displayTimeEnabled_ = false;
    bool allowProgressiveStreaming_ = false;
    bool progressiveStreamingArmed_ = false;
    bool lastFrameHadDeferredStaticChunks_ = false;
    std::uint64_t currentLandingGeneration_ = 0U;
    std::size_t totalStaticEstimatedBytes_ = 0U;
    std::size_t lastFrameTransitionUpdatedCount_ = 0U;
    std::uint64_t lastDynamicPatchRevision_ = 0U;
    std::uint64_t lastLiveBolideLedgerRevision_ = 0U;
    std::uint64_t lastLiveBolideThermalRevision_ = 0U;
    std::uint64_t lastLiveSeismicLedgerRevision_ = 0U;
    std::uint64_t lastLiveSeismicThermalRevision_ = 0U;
    std::uint64_t flowAnchorGeneration_ = 0U;
    engine::surfaceExplorer::SurfaceFlowFluidKind lastFlowFluidKind_ =
        engine::surfaceExplorer::SurfaceFlowFluidKind::Magma;
    double lastFlowAmbientSolidusKelvin_ = 0.0;
    double lastFlowAmbientLiquidusKelvin_ = 0.0;
    double lastFlowAmbientPercolation_ = 0.0;
    bool hasDynamicBaked_ = false;
    std::vector<SurfaceChunkCacheKey> lastDynamicKeys_;
    std::vector<SurfaceChunkCacheKey> lastStaticFallbackAncestors_;
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash> lastDeferredDynamicKeys_;

    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash> staticEntries_;
    std::unordered_set<SurfaceChunkCacheKey, SurfaceChunkCacheKeyHash> activeTransitionKeys_;
    std::unordered_map<SurfaceChunkCacheKey, CachedDynamicChunkBase, SurfaceChunkCacheKeyHash> dynamicBases_;
    std::unordered_map<SurfaceChunkCacheKey, CachedSurfaceChunkGeometry, SurfaceChunkCacheKeyHash> dynamicBakedEntries_;
};

} // namespace derivean::render::world
