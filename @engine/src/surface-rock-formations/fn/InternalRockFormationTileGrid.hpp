#pragma once

#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"

#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceRockFormations::detail {

// Exact power-of-two divisor of rockFormationTileSizeMeters (16 m / 1 m = 16 intervals) with at least 1 extra 1 m
// border ring on every side (19 x 19 = 361 nodes covering [-1 m, +17 m] for LOD0/LOD1) so rock bases track curved
// hillslopes tightly while adjacent tiles share bit-identical basal nodes across every seam.
inline constexpr double rockFormationBasalGridSpacingMeters = 1.0;

struct RockFormationBasalGeometrySample {
    double floorElevationMeters = 0.0;
    double floorSlopeEast = 0.0;
    double floorSlopeSouth = 0.0;
    RockFormationProvinceWeights provinceWeights{};
    glm::dvec2 strikeAxisChart{1.0, 0.0};
};

struct RockFormationBasalOpticsSample {
    double floorElevationMeters = 0.0;
    glm::vec3 rockAlbedoRgb{0.35f, 0.30f, 0.24f};
    float surfaceTemperatureKelvin = 288.0f;
    surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
};

struct RockFormationColumnNode {
    double floorElevationMeters = 0.0;
    RockFormationProvinceWeights provinceWeights{};
    glm::dvec2 strikeAxisChart{1.0, 0.0};
    glm::vec3 rockAlbedoRgb{0.35f, 0.30f, 0.24f};
    float surfaceTemperatureKelvin = 288.0f;
    surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
};

struct RockFormationBasalColumnGrid {
    glm::dvec2 gridOriginChartMeters{};
    double nodeSpacingMeters = rockFormationBasalGridSpacingMeters;
    std::uint32_t nodeCountX = 0U;
    std::uint32_t nodeCountZ = 0U;
    std::vector<RockFormationColumnNode> nodes;
    double minimumFloorElevationMeters = std::numeric_limits<double>::infinity();
    double maximumFloorElevationMeters = -std::numeric_limits<double>::infinity();
    double maximumFormationHeightMeters = 0.0;
    bool hasAnyActiveFormation = false;
    surfaceExplorer::SurfaceProcessPointSample centerProcessSample{};
    glm::dvec2 centerStrikeAxisChart{1.0, 0.0};
};

[[nodiscard]] RockFormationBasalColumnGrid sampleRockFormationBasalColumnGrid(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 tileOriginChartMeters, double opticalFilterWidthMeters,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    double horizontalGhostMarginMeters = rockFormationBasalGridSpacingMeters);

[[nodiscard]] RockFormationBasalGeometrySample interpolateRockFormationBasalGeometry(
    const RockFormationBasalColumnGrid& grid, glm::dvec2 chartPositionMeters) noexcept;

[[nodiscard]] RockFormationBasalOpticsSample interpolateRockFormationBasalOptics(
    const RockFormationBasalColumnGrid& grid, glm::dvec2 chartPositionMeters) noexcept;

[[nodiscard]] inline bool isRockFormationVertexStrictlyBuried(const RockFormationBasalGeometrySample& geometry,
                                                              double vertexElevationMeters,
                                                              float upwardNormalComponent) noexcept {
    const double heightAboveFloorMeters = vertexElevationMeters - geometry.floorElevationMeters;
    const double localFloorSlope = std::hypot(geometry.floorSlopeEast, geometry.floorSlopeSouth);
    const double requiredBurialMeters = 1.10 + 3.40 * simulation::math::evaluateSmoothStep(0.10, 0.55, localFloorSlope);
    return (heightAboveFloorMeters < (-requiredBurialMeters + 0.55) && upwardNormalComponent < -0.45f) ||
           heightAboveFloorMeters < -requiredBurialMeters;
}

// Removes strictly underground bottom-cap plates and excess flat-ground skirt triangles whose vertices all lie below
// the slope-adaptive burial depth while preserving full deep roots on steep ridges and watertight tile seams.
inline void pruneStrictlyUndergroundRockFormationTriangles(std::vector<std::uint32_t>& triangleIndicesInOut,
                                                           const std::vector<bool>& vertexStrictlyBuried) {
    if (triangleIndicesInOut.size() < 3U || vertexStrictlyBuried.empty()) {
        return;
    }
    const std::size_t vertexCount = vertexStrictlyBuried.size();
    std::size_t writeIndex = 0U;
    for (std::size_t triangleOffset = 0U; triangleOffset + 2U < triangleIndicesInOut.size(); triangleOffset += 3U) {
        const std::uint32_t firstIndex = triangleIndicesInOut[triangleOffset];
        const std::uint32_t secondIndex = triangleIndicesInOut[triangleOffset + 1U];
        const std::uint32_t thirdIndex = triangleIndicesInOut[triangleOffset + 2U];
        const bool indicesInRange = static_cast<std::size_t>(firstIndex) < vertexCount &&
                                    static_cast<std::size_t>(secondIndex) < vertexCount &&
                                    static_cast<std::size_t>(thirdIndex) < vertexCount;
        if (!indicesInRange || (vertexStrictlyBuried[firstIndex] && vertexStrictlyBuried[secondIndex] &&
                                vertexStrictlyBuried[thirdIndex])) {
            continue;
        }
        triangleIndicesInOut[writeIndex] = firstIndex;
        triangleIndicesInOut[writeIndex + 1U] = secondIndex;
        triangleIndicesInOut[writeIndex + 2U] = thirdIndex;
        writeIndex += 3U;
    }
    triangleIndicesInOut.resize(writeIndex);
}

} // namespace derivean::engine::surfaceRockFormations::detail
