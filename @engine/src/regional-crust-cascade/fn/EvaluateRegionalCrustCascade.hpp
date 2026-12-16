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

// Samples one cascade stage (Stage A 256 m, Stage B 16 m, or Stage C 2.0 m) at unitDirection with exact symmetric C^1
// cross-face cube-edge blending using zero-contention thread-local borrowed cache reads.
[[nodiscard]] RegionalCrustTileSample sampleRegionalCascadeStage(RegionalCrustCascadeCache& cache,
                                                                 const RegionalCrustSourceView& sourceView,
                                                                 const core::Vector3Double& unitDirection,
                                                                 RegionalCrustTileStage stage,
                                                                 core::WorkQueue* workQueue = nullptr,
                                                                 bool cacheOnlyNonBlocking = false);

// Evaluates the three-stage cascade with smooth edge cross-fades across Stage C -> Stage B -> Stage A -> L_surface +
// macro craters (or exact Stage C truth whenever options.forceAuthoritativeStageB is true).
// Writes cascadeWeightOut in [0, 1] indicating how much of the cascade sample should blend with L_surface + macro
// craters (1.0 inside Stage C / Stage B / Stage A, smoothly fading to 0.0 past 64 km).
[[nodiscard]] RegionalCrustTileSample sampleRegionalCascadeBlended(RegionalCrustCascadeCache& cache,
                                                                   const RegionalCrustSourceView& sourceView,
                                                                   const core::Vector3Double& unitDirection,
                                                                   const RegionalCascadeSamplingOptions& options,
                                                                   double& cascadeWeightOut,
                                                                   core::WorkQueue* workQueue = nullptr);

// Pre-warms missing Stage A, Stage B, and optional Stage C tiles in parallel on workQueue before concurrent baking.
void warmRegionalCascadeDirections(RegionalCrustCascadeCache& cache, const RegionalCrustSourceView& sourceView,
                                   std::span<const core::Vector3Double> stageADirections,
                                   std::span<const core::Vector3Double> stageBDirections, core::WorkQueue* workQueue,
                                   std::span<const core::Vector3Double> stageCDirections = {});

// Dispatches missing Stage C, Stage B, and Stage A tiles onto the cache's single background pre-warm thread.
void enqueueBackgroundRegionalCascadeDirections(RegionalCrustCascadeCache& cache,
                                                const RegionalCrustSourceView& sourceView,
                                                std::span<const core::Vector3Double> stageADirections,
                                                std::span<const core::Vector3Double> stageBDirections,
                                                std::span<const core::Vector3Double> stageCDirections = {});

} // namespace derivean::engine::regionalCrustCascade
