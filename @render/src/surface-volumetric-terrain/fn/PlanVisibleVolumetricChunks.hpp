#pragma once

#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBoundsKey.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainChunkPlanEntry.hpp"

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

// Active gate: enables 3D volumetric terrain strictly on cooled solid planetary worlds with valid process fields.
[[nodiscard]] bool isVolumetricTerrainEligible(const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

// Plans vertical 3D volumetric brick keys for eligible visible static chunks (edge 4..64 m within 512 m), excluding
// live bolide/seismic overlays, floating sea ice, and 64 m open-water chunks that lack Pass-2 translucent water.
void planVisibleVolumetricTerrainBricks(
    std::span<const glm::vec4> candidateStaticChunks, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& relief, double planetRadiusMeters, glm::dvec2 observerChartMeters,
    VolumetricChunkPlanCacheMap& chunkPlanCacheInOut, std::vector<PlannedVolumetricStaticChunk>& plannedChunksOut,
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey>& orderedRequestedBricksOut);

} // namespace derivean::render::world
