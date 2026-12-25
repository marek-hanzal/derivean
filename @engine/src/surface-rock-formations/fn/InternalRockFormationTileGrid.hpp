#pragma once

#include "crustal-impacts/schema/RegionalImpactCraterSet.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"
#include "surface-rock-formations/schema/RockFormationTileMesh.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceRockFormations::detail {

// Exact divisor of rockFormationTileSizeMeters (16 m / 2 m = 8 intervals) with 1 extra 2 m border ring on every side
// (11 x 11 = 121 nodes covering [-2 m, +18 m]) so adjacent tiles share bit-identical basal nodes around every seam.
inline constexpr double rockFormationBasalGridSpacingMeters = 2.0;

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
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters);

[[nodiscard]] RockFormationBasalGeometrySample interpolateRockFormationBasalGeometry(
    const RockFormationBasalColumnGrid& grid, glm::dvec2 chartPositionMeters) noexcept;

[[nodiscard]] RockFormationBasalOpticsSample interpolateRockFormationBasalOptics(
    const RockFormationBasalColumnGrid& grid, glm::dvec2 chartPositionMeters) noexcept;

} // namespace derivean::engine::surfaceRockFormations::detail
