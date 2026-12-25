#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocatedPlanetaryDelaunayTriangle.hpp"
#include "surface-relief/schema/MultiscaleLandformEvaluation.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-rock-formations/schema/RockFormationProvinceWeights.hpp"

#include <array>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceRockFormations {

struct RockFormationPointLandformContext {
    double macroElevationMeters = 0.0;
    double localElevationMeters = 0.0;
    double waterSurfaceElevationMeters = 0.0;
    bool hasNearbyWater = false;
    bool hasResolvedProcess = false;
    surfaceExplorer::SurfaceProcessPointSample processSample{};
    surfaceExplorer::MultiscaleLandformEvaluation landformEvaluation{};
    RockFormationProvinceWeights provinceWeights{};
};

// Purely physical deterministic province evaluation from committed rock-cycle lithology, deformation, climate, and
// multiscale landform exposure. Returns zero weights outside sandstone rock cities, humid karst, and sea cliffs.
[[nodiscard]] RockFormationProvinceWeights evaluateRockFormationProvinceWeights(
    const surfaceExplorer::SurfaceProcessPointSample& processSample,
    const surfaceExplorer::MultiscaleLandformEvaluation& landformEvaluation, double localElevationMeters,
    double waterSurfaceElevationMeters, bool hasNearbyWater, double surfaceTemperatureKelvin,
    double liquidMassFraction) noexcept;

// Conservative O(1) per-triangle pre-gate rejecting >90% of planetary surface without running landform stages.
[[nodiscard]] bool triangleMayActivateRockFormations(const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                     const std::array<std::uint32_t, 3U>& vertexCellIndices) noexcept;

// Evaluates shared landform, hydrosphere, and province weights at a located planetary surface point.
[[nodiscard]] RockFormationPointLandformContext evaluateRockFormationPointContext(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const surfaceExplorer::LocatedPlanetaryDelaunayTriangle& located, glm::dvec3 surfaceDirectionUnit,
    double overrideLocalElevationMeters = -1.0e30) noexcept;

// Projects geographic (strikeEast, strikeNorth) at surfaceDirectionUnit into a canonical unit vector in chart (East,
// South) coordinates for SDF evaluation and SurfaceLightingClipmap top-envelope queries.
[[nodiscard]] glm::dvec2 projectStrikeDirectionToChartBasis(const surfaceExplorer::SurfaceExplorer& explorer,
                                                            double radiusMeters, glm::dvec2 chartPointMeters,
                                                            glm::dvec3 surfaceDirectionUnit, double strikeEast,
                                                            double strikeNorth) noexcept;

[[nodiscard]] RockFormationProvinceWeights sampleRockFormationProvinceAtChartPoint(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 chartPointMeters, std::uint32_t& hintTriangleIndexInOut,
    const surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangleRegion = nullptr) noexcept;

// Fast conservative 3x3 (4 corners + 4 edge midpoints + center) tile activation gate returning false immediately
// outside provinces.
[[nodiscard]] bool doesRockFormationTileActivate(
    const surfaceExplorer::SurfaceExplorer& explorer, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    double radiusMeters, glm::dvec2 tileOriginChartMeters, std::uint32_t* hintTriangleIndexInOut = nullptr,
    const surfaceExplorer::SingleDelaunayTriangleRegion* sharedSingleTriangle = nullptr) noexcept;

} // namespace derivean::engine::surfaceRockFormations
