#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkCacheKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainChunkPlanEntry.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

// Associates one eligible static surface chunk with the vertical 3D volumetric bricks required to cover it atomically.
struct PlannedVolumetricStaticChunk {
    SurfaceChunkBoundsKey chunkBoundsKey{};
    double distanceFromObserverMeters = 0.0;
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey> brickKeys;
};

using VolumetricChunkPlanCacheMap =
    std::unordered_map<SurfaceChunkBoundsKey, VolumetricTerrainChunkPlanEntry, SurfaceChunkBoundsKeyHash>;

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

// Active gate: enables 3D volumetric terrain strictly on cooled solid planetary worlds with valid process fields.
[[nodiscard]] bool isVolumetricTerrainEligible(const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

// Plans vertical 3D volumetric brick keys for camera-independent 360-degree eligible static chunks (edge 4..64 m
// within 512 m), excluding chunks covered by active static heightfield fallback ancestors, live bolide/seismic
// overlays, floating sea ice, and 64 m open-water chunks that lack Pass-2 translucent water.
void planVisibleVolumetricTerrainBricks(
    std::span<const glm::vec4> candidateStaticChunks, std::span<const SurfaceChunkCacheKey> staticFallbackAncestors,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 observerChartMeters, VolumetricChunkPlanCacheMap& chunkPlanCacheInOut,
    std::vector<PlannedVolumetricStaticChunk>& plannedChunksOut,
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& orderedRequestedBricksOut);

} // namespace derivean::render::world
