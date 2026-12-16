#pragma once

#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTile.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "regional-crust-cascade/service/RegionalCrustCascadeCache.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <memory>
#include <span>

namespace derivean::engine::regionalCrustCascade {

// Samples one cascade stage (Stage A 256 m or Stage B 16 m) at unitDirection with exact symmetric C^1 cross-face
// cube-edge blending using zero-contention thread-local borrowed cache reads.
[[nodiscard]] RegionalCrustTileSample sampleRegionalCascadeStage(RegionalCrustCascadeCache& cache,
                                                                 const RegionalCrustSourceView& sourceView,
                                                                 const core::Vector3Double& unitDirection,
                                                                 RegionalCrustTileStage stage,
                                                                 core::WorkQueue* workQueue = nullptr,
                                                                 bool cacheOnlyNonBlocking = false);

// Evaluates the two-stage cascade with smooth 10% edge cross-fades across Stage B -> Stage A -> L_surface + macro
// craters (or exact Stage B truth whenever options.forceAuthoritativeStageB is true).
// Writes cascadeWeightOut in [0, 1] indicating how much of the cascade sample should blend with L_surface + macro
// craters (1.0 inside Stage B / Stage A, smoothly fading to 0.0 past 64 km).
[[nodiscard]] RegionalCrustTileSample sampleRegionalCascadeBlended(RegionalCrustCascadeCache& cache,
                                                                   const RegionalCrustSourceView& sourceView,
                                                                   const core::Vector3Double& unitDirection,
                                                                   const RegionalCascadeSamplingOptions& options,
                                                                   double& cascadeWeightOut,
                                                                   core::WorkQueue* workQueue = nullptr);

// Pre-warms missing Stage A and Stage B tiles in parallel on workQueue before concurrent chunk or clipmap baking.
void warmRegionalCascadeDirections(RegionalCrustCascadeCache& cache, const RegionalCrustSourceView& sourceView,
                                   std::span<const core::Vector3Double> stageADirections,
                                   std::span<const core::Vector3Double> stageBDirections, core::WorkQueue* workQueue);

// Dispatches missing Stage A and Stage B tiles onto the cache's single background pre-warm thread without blocking.
void enqueueBackgroundRegionalCascadeDirections(RegionalCrustCascadeCache& cache,
                                                std::shared_ptr<const void> ownerKeepAlive,
                                                const RegionalCrustSourceView& sourceView,
                                                std::span<const core::Vector3Double> stageADirections,
                                                std::span<const core::Vector3Double> stageBDirections);

} // namespace derivean::engine::regionalCrustCascade
