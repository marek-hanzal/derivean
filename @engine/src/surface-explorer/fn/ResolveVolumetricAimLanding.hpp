#pragma once

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

inline constexpr double nearFieldVolumetricNormalStepMeters = 0.08;
inline constexpr double nearFieldVolumetricWalkClearanceMeters = 0.35;
inline constexpr double nearFieldVolumetricLowCeilingClearanceMeters = 0.08;
inline constexpr double nearFieldVolumetricWalkableNormalThresholdY = 0.65;
inline constexpr double nearFieldVolumetricOverhangCeilingNormalThresholdY = -0.25;
inline constexpr double nearFieldVolumetricCliffBackoffMeters = static_cast<double>(surfacePlayerRadiusMeters) + 0.25;

struct NearFieldVolumetricRaySample {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    glm::dvec3 chartPointMeters{0.0, 0.0, 0.0};
    surfaceVolumetricTerrain::VolumetricTerrainColumnContext column{};
    double signedDistanceMeters = 1.0;
    bool hitOpenWaterSurface = false;
    bool valid = false;
};

struct ResolvedVolumetricWalkLanding {
    glm::dvec3 targetDirectionUnit{0.0, 1.0, 0.0};
    double targetFeetElevationMeters = 0.0;
};

[[nodiscard]] inline double sampleSolidBedElevationForVolumetricSlopeMeters(const SurfaceExplorer& explorer,
                                                                            const PlanetarySurfaceRelief& planetary,
                                                                            double radiusMeters,
                                                                            glm::dvec2 chartPositionMeters,
                                                                            std::uint32_t& triangleHintInOut) noexcept {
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
    glm::dvec2 chartPositionMeters, std::uint32_t& triangleHintInOut) noexcept {
    auto column = surfaceVolumetricTerrain::sampleVolumetricTerrainColumn(
        explorer, planetary, radiusMeters, chartPositionMeters, explorer.chartMeters, triangleHintInOut, 0.25);
    constexpr double halfStepMeters = 0.5;
    const double eastPlusMeters = sampleSolidBedElevationForVolumetricSlopeMeters(
        explorer, planetary, radiusMeters, {chartPositionMeters.x + halfStepMeters, chartPositionMeters.y},
        triangleHintInOut);
    const double eastMinusMeters = sampleSolidBedElevationForVolumetricSlopeMeters(
        explorer, planetary, radiusMeters, {chartPositionMeters.x - halfStepMeters, chartPositionMeters.y},
        triangleHintInOut);
    const double southPlusMeters = sampleSolidBedElevationForVolumetricSlopeMeters(
        explorer, planetary, radiusMeters, {chartPositionMeters.x, chartPositionMeters.y + halfStepMeters},
        triangleHintInOut);
    const double southMinusMeters = sampleSolidBedElevationForVolumetricSlopeMeters(
        explorer, planetary, radiusMeters, {chartPositionMeters.x, chartPositionMeters.y - halfStepMeters},
        triangleHintInOut);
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

[[nodiscard]] inline glm::dvec3 computeVolumetricAimHitNormal(const SurfaceExplorer& explorer,
                                                              const PlanetarySurfaceRelief& planetary,
                                                              double radiusMeters,
                                                              const NearFieldVolumetricRaySample& hitSample,
                                                              std::uint32_t& triangleHintInOut) noexcept {
    if (hitSample.hitOpenWaterSurface) {
        return glm::dvec3{0.0, 1.0, 0.0};
    }
    const glm::dvec3 point = hitSample.chartPointMeters;
    constexpr double delta = nearFieldVolumetricNormalStepMeters;
    const auto sampleOffsetColumn = [&](double offsetEast, double offsetSouth) noexcept {
        return sampleVolumetricColumnWithSlopeGradient(
            explorer, planetary, radiusMeters, {point.x + offsetEast, point.z + offsetSouth}, triangleHintInOut);
    };
    const double distancePlusEast = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
        sampleOffsetColumn(delta, 0.0), {point.x + delta, point.y, point.z});
    const double distanceMinusEast = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
        sampleOffsetColumn(-delta, 0.0), {point.x - delta, point.y, point.z});
    const double distancePlusUp = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
        hitSample.column, {point.x, point.y + delta, point.z});
    const double distanceMinusUp = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
        hitSample.column, {point.x, point.y - delta, point.z});
    const double distancePlusSouth = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
        sampleOffsetColumn(0.0, delta), {point.x, point.y, point.z + delta});
    const double distanceMinusSouth = surfaceVolumetricTerrain::evaluateVolumetricTerrainSignedDistanceMeters(
        sampleOffsetColumn(0.0, -delta), {point.x, point.y, point.z - delta});
    const glm::dvec3 gradient{distancePlusEast - distanceMinusEast, distancePlusUp - distanceMinusUp,
                              distancePlusSouth - distanceMinusSouth};
    const double gradientLength = glm::length(gradient);
    return (std::isfinite(gradientLength) && gradientLength > 1.0e-9) ? (gradient / gradientLength)
                                                                      : glm::dvec3{0.0, 1.0, 0.0};
}

[[nodiscard]] inline ResolvedVolumetricWalkLanding resolveVolumetricAimWalkLanding(
    const SurfaceExplorer& explorer, const PlanetarySurfaceRelief& planetary, double radiusMeters,
    glm::dvec3 lookWorldUnit, const NearFieldVolumetricRaySample& hitSample,
    const NearFieldVolumetricRaySample& fallbackAirSample, std::uint32_t& triangleHintInOut) noexcept {
    const glm::dvec3 hitPoint = hitSample.chartPointMeters;
    const glm::dvec3 outwardNormal =
        computeVolumetricAimHitNormal(explorer, planetary, radiusMeters, hitSample, triangleHintInOut);
    const auto evaluatePointSignedDistance = [&](glm::dvec2 chartMeters, double elevationMeters) noexcept {
        const auto column =
            sampleVolumetricColumnWithSlopeGradient(explorer, planetary, radiusMeters, chartMeters, triangleHintInOut);
        return evaluateCombinedVolumetricAimSignedDistanceMeters(column,
                                                                 {chartMeters.x, elevationMeters, chartMeters.y});
    };

    glm::dvec2 targetChartMeters{hitPoint.x, hitPoint.z};
    double targetFeetElevationMeters = hitPoint.y + nearFieldVolumetricWalkClearanceMeters;

    if (outwardNormal.y >= nearFieldVolumetricWalkableNormalThresholdY) {
        const double headClearanceDistance = evaluateCombinedVolumetricAimSignedDistanceMeters(
            hitSample.column,
            {hitPoint.x, targetFeetElevationMeters + static_cast<double>(surfacePlayerHeightMeters), hitPoint.z});
        if (headClearanceDistance <= 0.08) {
            targetFeetElevationMeters = hitPoint.y + nearFieldVolumetricLowCeilingClearanceMeters;
        }
        constexpr double perimeterProbeRadiusMeters = static_cast<double>(surfacePlayerRadiusMeters) + 0.02;
        const std::array<glm::dvec2, 4U> perimeterOffsets{{
            {perimeterProbeRadiusMeters, 0.0},
            {-perimeterProbeRadiusMeters, 0.0},
            {0.0, perimeterProbeRadiusMeters},
            {0.0, -perimeterProbeRadiusMeters},
        }};
        bool perimeterClippedSolid = false;
        for (const glm::dvec2& offset : perimeterOffsets) {
            if (evaluatePointSignedDistance(targetChartMeters + offset, targetFeetElevationMeters) <= 0.0) {
                perimeterClippedSolid = true;
                break;
            }
        }
        if (perimeterClippedSolid) {
            const glm::dvec2 horizontalNormal{outwardNormal.x, outwardNormal.z};
            const double horizontalLength = glm::length(horizontalNormal);
            if (horizontalLength > 0.15) {
                targetChartMeters += (horizontalNormal / horizontalLength) * nearFieldVolumetricWalkClearanceMeters;
            }
        }
    } else {
        glm::dvec2 backoffHorizontal{outwardNormal.x, outwardNormal.z};
        double backoffLength = glm::length(backoffHorizontal);
        if (backoffLength <= 0.15) {
            backoffHorizontal = {-glm::dot(lookWorldUnit, explorer.east), -glm::dot(lookWorldUnit, explorer.south)};
            backoffLength = glm::length(backoffHorizontal);
        }
        if (backoffLength > 1.0e-6) {
            targetChartMeters += (backoffHorizontal / backoffLength) * nearFieldVolumetricCliffBackoffMeters;
        }
        if (outwardNormal.y < nearFieldVolumetricOverhangCeilingNormalThresholdY) {
            targetFeetElevationMeters = hitPoint.y - static_cast<double>(surfacePlayerHeightMeters) - 0.15;
            if (evaluatePointSignedDistance(targetChartMeters, targetFeetElevationMeters) <= 0.0) {
                for (int probeStep = 1; probeStep <= 12; ++probeStep) {
                    const double candidateElevation = targetFeetElevationMeters + static_cast<double>(probeStep) * 0.15;
                    if (evaluatePointSignedDistance(targetChartMeters, candidateElevation) > 0.05) {
                        targetFeetElevationMeters = candidateElevation;
                        break;
                    }
                }
            }
        }
    }

    if (evaluatePointSignedDistance(targetChartMeters, targetFeetElevationMeters) <= 0.0 && fallbackAirSample.valid &&
        fallbackAirSample.signedDistanceMeters > 0.0) {
        targetChartMeters = {fallbackAirSample.chartPointMeters.x, fallbackAirSample.chartPointMeters.z};
        targetFeetElevationMeters = fallbackAirSample.chartPointMeters.y;
    }

    const glm::dvec3 targetDirectionUnit = glm::normalize(surfaceDirectionToWorld(
        explorer, {targetChartMeters.x / radiusMeters, 1.0, targetChartMeters.y / radiusMeters}));
    return ResolvedVolumetricWalkLanding{
        .targetDirectionUnit = targetDirectionUnit,
        .targetFeetElevationMeters = targetFeetElevationMeters,
    };
}

} // namespace derivean::engine::surfaceExplorer::detail
