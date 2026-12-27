#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

[[nodiscard]] inline double sampleSolidBedElevationForVolumetricSlopeMeters(
    const SurfaceExplorer& explorer, const PlanetarySurfaceRelief& planetary, double radiusMeters,
    glm::dvec2 chartPositionMeters, std::uint32_t& triangleHintInOut,
    const SurfaceRelief* liveRelief = nullptr) noexcept {
    if (liveRelief != nullptr && hasAnyActiveSurfaceReliefOverlay(*liveRelief)) {
        return surfaceVolumetricTerrain::sampleVolumetricTerrainColumn(explorer, planetary, radiusMeters,
                                                                       chartPositionMeters, triangleHintInOut, 0.25,
                                                                       1.0, nullptr, nullptr, liveRelief, true)
            .solidBedElevationMeters;
    }
    const glm::dvec2 angularOffset = chartPositionMeters / radiusMeters;
    const glm::dvec3 directionUnit =
        glm::normalize(surfaceDirectionToWorld(explorer, {angularOffset.x, 1.0, angularOffset.y}));
    double sampledElevationMeters = 0.0;
    const SurfaceMaterialSample materialSample = samplePlanetarySurfaceWithHint(
        planetary, directionUnit, triangleHintInOut, &sampledElevationMeters, nullptr, nullptr, false, nullptr, 0.25);
    const auto& ocean = materialSample.oceanSurfaceDecomposition;
    if (!ocean.hasWater) {
        return sampledElevationMeters;
    }
    if (ocean.seaIceBlendWeight >= surfaceVolumetricTerrain::volumetricConsolidatedSeaIceThreshold) {
        return ocean.waterSurfaceReferenceElevationMeters + ocean.liquidWaveDisplacementMeters +
               std::max(0.0, ocean.seaIceFreeboardDeltaMeters);
    }
    const double quantizedFloor = std::round((ocean.waterSurfaceReferenceElevationMeters -
                                              surfaceVolumetricTerrain::volumetricOpaqueSeabedMaximumDepthMeters) /
                                             8.0) *
                                  8.0;
    return std::max(ocean.solidBedElevationMeters,
                    std::min(quantizedFloor, ocean.waterSurfaceReferenceElevationMeters));
}

// Populates finite-difference macro slope gradients matching InterpolateVolumetricTerrainColumn so overhangs,
// talus, clay cracks, and snow shedding match the 3D brick mesher identically during single-ray queries.
[[nodiscard]] inline surfaceVolumetricTerrain::VolumetricTerrainColumnContext sampleVolumetricColumnWithSlopeGradient(
    const SurfaceExplorer& explorer, const PlanetarySurfaceRelief& planetary, double radiusMeters,
    glm::dvec2 chartPositionMeters, std::uint32_t& triangleHintInOut,
    const SurfaceRelief* liveRelief = nullptr) noexcept {
    auto column = surfaceVolumetricTerrain::sampleVolumetricTerrainColumn(explorer, planetary, radiusMeters,
                                                                          chartPositionMeters, triangleHintInOut, 0.25,
                                                                          1.0, nullptr, nullptr, liveRelief, true);
    constexpr double halfStepMeters = 0.5;
    const double eastPlusMeters = sampleSolidBedElevationForVolumetricSlopeMeters(
        explorer, planetary, radiusMeters, {chartPositionMeters.x + halfStepMeters, chartPositionMeters.y},
        triangleHintInOut, liveRelief);
    const double eastMinusMeters = sampleSolidBedElevationForVolumetricSlopeMeters(
        explorer, planetary, radiusMeters, {chartPositionMeters.x - halfStepMeters, chartPositionMeters.y},
        triangleHintInOut, liveRelief);
    const double southPlusMeters = sampleSolidBedElevationForVolumetricSlopeMeters(
        explorer, planetary, radiusMeters, {chartPositionMeters.x, chartPositionMeters.y + halfStepMeters},
        triangleHintInOut, liveRelief);
    const double southMinusMeters = sampleSolidBedElevationForVolumetricSlopeMeters(
        explorer, planetary, radiusMeters, {chartPositionMeters.x, chartPositionMeters.y - halfStepMeters},
        triangleHintInOut, liveRelief);
    column.macroGradientEast = eastPlusMeters - eastMinusMeters;
    column.macroGradientSouth = southPlusMeters - southMinusMeters;
    column.macroSlopeMagnitude =
        std::max(column.macroSlopeMagnitude, std::hypot(column.macroGradientEast, column.macroGradientSouth));
    return column;
}

[[nodiscard]] inline double evaluateCombinedVolumetricAimSignedDistanceMeters(
    const surfaceVolumetricTerrain::VolumetricTerrainColumnContext& column, glm::dvec3 chartPointMeters,
    bool* hitOpenWaterOut = nullptr) noexcept {
    double signedDistanceMeters =
        surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(column, chartPointMeters);
    bool hitOpenWater = false;
    if (column.hasWater && !column.consolidatedSeaIce && std::isfinite(column.waterSurfaceElevationMeters)) {
        const double waterSignedDistanceMeters = chartPointMeters.y - column.waterSurfaceElevationMeters;
        if (waterSignedDistanceMeters < signedDistanceMeters) {
            signedDistanceMeters = waterSignedDistanceMeters;
            hitOpenWater = true;
        }
    }
    if (hitOpenWaterOut != nullptr) {
        *hitOpenWaterOut = hitOpenWater;
    }
    return signedDistanceMeters;
}

} // namespace derivean::engine::surfaceExplorer::detail
