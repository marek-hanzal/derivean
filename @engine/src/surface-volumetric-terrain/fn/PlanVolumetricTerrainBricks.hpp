#pragma once

#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricHorizontalFootprintPlan.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain {

// Emits the deterministic active vertical brick keys overlapping a pre-hoisted horizontal column grid.
[[nodiscard]] std::vector<VolumetricTerrainBrickKey> planVolumetricTerrainBricksFromColumnGrid(
    const VolumetricTerrainColumnGrid& columnGrid, std::uint8_t coarseEdgesMask = 0U);

// Evaluates tight per-column vertical slab bounds and water/sea-ice flags for one horizontal chunk footprint.
[[nodiscard]] VolumetricHorizontalFootprintPlan evaluateVolumetricHorizontalFootprintPlan(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, std::int32_t westMeters, std::int32_t northMeters, std::uint32_t brickEdgeMeters,
    std::uint32_t& triangleHintInOut, const surfaceExplorer::SurfaceRelief* liveRelief = nullptr) noexcept;

// Converts balanced quadtree chunks (edgeMeters in [4, 128] within volumetricTerrainCutoffRadiusMeters) into the
// deterministic active set of 3D volumetric brick keys with O(1) sparse vertical envelope culling.
[[nodiscard]] std::vector<VolumetricTerrainBrickKey> planVolumetricTerrainBricks(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, const surfaceExplorer::SurfaceChunkStream& chunkStream, glm::dvec2 observerChartMeters,
    const surfaceExplorer::SurfaceRelief* liveRelief = nullptr);

// Selects local high-detail (LOD 0 / LOD 1) volumetric brick keys around the player for unified 3D Jolt WALK collision.
[[nodiscard]] std::vector<VolumetricTerrainBrickKey> selectVolumetricCollisionBricks(
    std::span<const VolumetricTerrainBrickKey> plannedBricks, glm::dvec3 playerChartMeters,
    double selectionRadiusMeters = volumetricCollisionSelectionRadiusMeters);

} // namespace derivean::engine::surfaceVolumetricTerrain
