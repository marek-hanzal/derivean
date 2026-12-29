// Clean raw SCVT planetary point evaluation combining linear Delaunay column interpolation, authoritative
// @simulation impact craters, and pure raw hydrosphere state with zero legacy v5 procedural relief or optics.
#pragma once

#include "surface-relief/fn/ApplyAuthoritativeImpactCraterOverlay.hpp"
#include "surface-relief/fn/ApplyRawHydrosphereSurfaceOverlay.hpp"
#include "surface-relief/fn/EvaluateUnifiedCrustalPoint.hpp"
#include "surface-relief/fn/InternalPlanetaryOverlayLayerStack.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"
#include "surface-relief/schema/PlanetaryCascadeTypes.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline double computeThreeDimensionalMeshRegionalFilterWidthMeters(double meshSpacingMeters) noexcept {
    if (!std::isfinite(meshSpacingMeters) || meshSpacingMeters <= 0.0) {
        return 0.0;
    }
    return meshSpacingMeters;
}

inline void applyImpactCraterCatalogEvaluation(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    UnifiedCrustalPointEvaluation& evaluationInOut,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr, bool elevationOnly = false) noexcept {
    if (!relief.hasImpactCraters || !relief.grid || !relief.impactCatalog || !relief.impactSpatialIndex) {
        return;
    }
    applyAuthoritativeImpactCraterOverlay(*relief.grid, *relief.impactCatalog, *relief.impactSpatialIndex, direction,
                                          nearestCellIndex, evaluationInOut.elevationMeters,
                                          elevationOnly ? nullptr : &evaluationInOut.matteAlbedoRgb,
                                          elevationOnly ? nullptr : &evaluationInOut.impactCraterOptical,
                                          regionalImpactCraters, preLocatedVertices, preLocatedWeights);
}

// Applies strictly authoritative @simulation impact craters and raw SCVT hydrosphere onto linearly interpolated
// column topography. Zero legacy v5 procedural landforms, geological optics, or solidified basalt crust noise.
inline void applyPlanetaryCrustCratersAndHydrosphere(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& barycentricWeights, float surfaceTemperatureKelvin,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters,
    const std::array<std::uint32_t, 3U>* vertexCellIndices, bool elevationOnly, double /*filterWidthMeters*/,
    UnifiedCrustalPointEvaluation& evaluationInOut,
    const std::array<SurfaceProcessPointSample, 3U>* /*cachedProcessCorners*/ = nullptr) noexcept {
    const double temperatureKelvin = static_cast<double>(surfaceTemperatureKelvin);
    glm::vec3* mutableAlbedo = elevationOnly ? nullptr : &evaluationInOut.matteAlbedoRgb;
    evaluationInOut.landformEvaluation = {};

    if (!elevationOnly && vertexCellIndices != nullptr && !relief.cellOpticalProperties.empty()) {
        evaluationInOut.opticalProperties = interpolateTriangleSurfaceOpticalProperties(
            relief.cellOpticalProperties, *vertexCellIndices, barycentricWeights);
    }

    applyImpactCraterCatalogEvaluation(relief, direction, nearestCellIndex, evaluationInOut, regionalImpactCraters,
                                       vertexCellIndices, &barycentricWeights, elevationOnly);

    if (relief.hasAuthoritativeSurfaceWater && vertexCellIndices != nullptr) {
        applyRawHydrosphereSurfaceOverlay(relief.hydrosphere, *vertexCellIndices, barycentricWeights, temperatureKelvin,
                                          evaluationInOut.elevationMeters, mutableAlbedo,
                                          &evaluationInOut.oceanSurfaceDecomposition,
                                          elevationOnly ? nullptr : &evaluationInOut.opticalProperties);
    }

    if (!elevationOnly) {
        evaluationInOut.opticalProperties = sanitizeSurfaceOpticalProperties(
            evaluationInOut.opticalProperties, evaluationInOut.effectiveTemperatureKelvin);
        evaluationInOut.layerStack = finalizePlanetaryOverlaySurfaceMaterialLayerStack(
            evaluationInOut.layerStack, false, evaluationInOut.impactCraterOptical,
            evaluationInOut.oceanSurfaceDecomposition, evaluationInOut.opticalProperties);
    }
}

[[nodiscard]] inline UnifiedCrustalPointEvaluation evaluatePlanetarySurfacePointWithCascade(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& /*vertexDamages*/,
    const std::array<double, 3U>& /*vertexSlopes*/, const std::array<double, 3U>& barycentricWeights,
    float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo,
    const regionalCrustCascade::RegionalCascadeSamplingOptions* /*cascadeOptions*/ = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* vertexCellIndices = nullptr, bool elevationOnly = false,
    double filterWidthMeters = 0.25,
    const std::array<SurfaceProcessPointSample, 3U>* cachedProcessCorners = nullptr) noexcept {
    auto evaluated = evaluateLinearColumnSurfacePoint(vertexElevations, barycentricWeights, surfaceTemperatureKelvin,
                                                      fallbackAlbedo);
    applyPlanetaryCrustCratersAndHydrosphere(relief, direction, nearestCellIndex, barycentricWeights,
                                             surfaceTemperatureKelvin, regionalImpactCraters, vertexCellIndices,
                                             elevationOnly, filterWidthMeters, evaluated, cachedProcessCorners);
    return evaluated;
}

[[nodiscard]] inline DualStagePlanetaryPointEvaluation evaluatePlanetarySurfaceDualStagePoint(
    const PlanetarySurfaceRelief& relief, const core::Vector3Double& direction, std::uint32_t nearestCellIndex,
    const std::array<double, 3U>& vertexElevations, const std::array<double, 3U>& vertexDamages,
    const std::array<double, 3U>& vertexSlopes, const std::array<double, 3U>& barycentricWeights,
    float surfaceTemperatureKelvin, const glm::vec3& fallbackAlbedo, PlanetaryCascadeEvaluationMode /*evaluationMode*/,
    bool /*cacheOnlyNonBlocking*/, PlanetaryCascadeTileFootprint* /*footprint*/ = nullptr,
    const simulation::crustalImpacts::RegionalImpactCraterSet* regionalImpactCraters = nullptr,
    const std::array<std::uint32_t, 3U>* vertexCellIndices = nullptr, bool elevationOnly = false,
    double filterWidthMeters = 0.25,
    const std::array<SurfaceProcessPointSample, 3U>* cachedProcessCorners = nullptr) noexcept {
    const auto primary = evaluatePlanetarySurfacePointWithCascade(
        relief, direction, nearestCellIndex, vertexElevations, vertexDamages, vertexSlopes, barycentricWeights,
        surfaceTemperatureKelvin, fallbackAlbedo, nullptr, regionalImpactCraters, vertexCellIndices, elevationOnly,
        filterWidthMeters, cachedProcessCorners);
    return {.primary = primary, .secondary = primary, .hasDistinctSecondary = false};
}

} // namespace derivean::engine::surfaceExplorer
