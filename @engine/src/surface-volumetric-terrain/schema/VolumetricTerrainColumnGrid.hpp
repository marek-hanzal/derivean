#pragma once

#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "terrain-archetypes/schema/PreparedGeologicalColumnStack.hpp"
#include "terrain-archetypes/schema/SharedColumnHorizonProfile.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain {

// Hoisted horizontal column field for a single (originEastMeters, originSouthMeters, brickEdgeMeters) footprint.
// Stores the 7x7 authoritative planetary anchor grid (extending beyond the 1-cell ghost apron for bit-exact gradient
// stencils across horizontal seams) alongside the 19x19 corner column grid and tight active elevation envelope.
struct VolumetricTerrainColumnGrid {
    std::int32_t originEastMeters = 0;
    std::int32_t originSouthMeters = 0;
    std::uint32_t brickEdgeMeters = volumetricMinimumBrickEdgeMeters;
    double voxelSpacingMeters = 0.25;
    glm::dvec2 anchorOriginChartMeters{0.0, 0.0};
    double anchorSpacingMeters = 1.0;
    std::uint32_t anchorCountPerSide = volumetricColumnAnchorCountPerSide;
    std::uint32_t cornerCountPerSide = volumetricBrickSampledCornersPerSide;
    double sculptingLevelOfDetailWeight = 1.0;
    glm::dvec3 chartEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 chartSouthUnit{0.0, 0.0, 1.0};
    std::vector<VolumetricTerrainColumnContext> anchorColumns;
    std::vector<VolumetricTerrainColumnContext> cornerColumns;
    std::vector<terrainArchetypes::SharedColumnHorizonProfile> uniqueHorizonProfiles;
    std::vector<std::uint16_t> cornerHorizonProfileIndices;
    std::vector<terrainArchetypes::PreparedGeologicalColumnStack> cornerGeologicalColumnStacks;
    const simulation::columnStratigraphy::ColumnStratigraphyState* stratigraphyState = nullptr;
    bool hasActiveGeologicalVolumeStack = false;
    double minimumSolidBedElevationMeters = std::numeric_limits<double>::infinity();
    double maximumSolidBedElevationMeters = -std::numeric_limits<double>::infinity();
    double minimumEnvelopeElevationMeters = std::numeric_limits<double>::infinity();
    double maximumEnvelopeElevationMeters = -std::numeric_limits<double>::infinity();
    bool hasPlanetaryConsolidatedSeaIce = false;
    bool valid = false;
};

} // namespace derivean::engine::surfaceVolumetricTerrain
