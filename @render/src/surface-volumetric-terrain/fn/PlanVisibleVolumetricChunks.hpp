#pragma once

#include "planet-surface/fn/HashSurfaceChunkKeys.hpp"
#include "planet-surface/schema/SurfaceChunkBoundsKey.hpp"
#include "planet-surface/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InvalidateVolumetricChunkPlanCache.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_set>
#include <vector>

namespace derivean::render::world {

using CoveredVolumetricStaticChunkSet = std::unordered_set<SurfaceChunkBoundsKey, SurfaceChunkBoundsKeyHash>;

// Associates one eligible static surface chunk with the vertical 3D volumetric bricks required to cover it atomically.
struct PlannedVolumetricStaticChunk {
    SurfaceChunkBoundsKey chunkBoundsKey{};
    double distanceFromObserverMeters = 0.0;
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey> brickKeys;
};

// Computes horizontal Euclidean distance in meters from observerChartMeters to a chart-space chunk rectangle.
[[nodiscard]] inline double computeHorizontalChunkDistanceMeters(glm::dvec2 observerChartMeters,
                                                                 double minimumEastMeters, double maximumEastMeters,
                                                                 double minimumSouthMeters,
                                                                 double maximumSouthMeters) noexcept {
    const double deltaEast =
        std::max({minimumEastMeters - observerChartMeters.x, 0.0, observerChartMeters.x - maximumEastMeters});
    const double deltaSouth =
        std::max({minimumSouthMeters - observerChartMeters.y, 0.0, observerChartMeters.y - maximumSouthMeters});
    return std::hypot(deltaEast, deltaSouth);
}

// Active gate: enables 3D volumetric terrain across all valid planetary worlds (molten, ocean, sea-ice, and fallback).
[[nodiscard]] bool isVolumetricTerrainEligible(const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

// Plans vertical 3D volumetric brick keys for Band A tiles assigned by ThreeBandTilePartitioner (including +/-20%
// hysteresis), with zero molten/water/sea-ice skip gates. Prioritizes frustum-visible camera chunks before off-screen
// near-field shadow chunks and parallelizes cold footprint cache misses on workQueue when available.
void planVisibleVolumetricTerrainBricks(
    std::span<const glm::vec4> candidateBandAChunks, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters, glm::dvec2 observerChartMeters,
    VolumetricChunkPlanCacheMap& chunkPlanCacheInOut, std::vector<PlannedVolumetricStaticChunk>& plannedChunksOut,
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& orderedRequestedBricksOut,
    const CoveredVolumetricStaticChunkSet* cameraOwnedKeys = nullptr, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::render::world
