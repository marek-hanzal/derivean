#pragma once

#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainElevationRange.hpp"

#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {

// Evaluates a single authoritative 2D volumetric terrain column context at chart coordinates (east, south).
[[nodiscard]] VolumetricTerrainColumnContext sampleVolumetricTerrainColumn(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 chartPositionMeters, glm::dvec2 observerChartMeters,
    std::uint32_t& triangleHintInOut, double filterWidthMeters = 0.25,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr) noexcept;

// Hoists the 7x7 authoritative planetary anchor grid and populates the 19x19 corner column grid + tight vertical
// elevation envelope once per horizontal (originEastMeters, originSouthMeters, brickEdgeMeters) brick footprint.
[[nodiscard]] VolumetricTerrainColumnGrid sampleVolumetricTerrainColumnGrid(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, std::int32_t originEastMeters, std::int32_t originSouthMeters, std::uint32_t brickEdgeMeters,
    glm::dvec2 observerChartMeters);

// O(1) bilinear interpolation from the hoisted 7x7 anchor grid for bit-exact off-corner Hermite crossings and normals.
[[nodiscard]] VolumetricTerrainColumnContext interpolateVolumetricTerrainColumn(
    const VolumetricTerrainColumnGrid& columnGrid, glm::dvec2 chartPositionMeters) noexcept;

// O(1) sparse vertical culling: returns the exact range of vertical brick elevation origins overlapping the active
// 3D volumetric shell of a hoisted column grid.
[[nodiscard]] VolumetricTerrainElevationRange computeActiveVolumetricBrickElevationRange(
    const VolumetricTerrainColumnGrid& columnGrid) noexcept;

} // namespace derivean::engine::surfaceVolumetricTerrain
