#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricAnalyticalNormals.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalDetail.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// One-pass analytical 3D gradient of the smooth bedrock and talus shell for QEF normals (zero 1D terrace waves).
[[nodiscard]] inline glm::dvec3 evaluatePreparedVolumetricAnalyticalGradient(const PreparedVolumetricColumn& prepared,
                                                                             double elevationMeters,
                                                                             glm::dvec3 chartEastUnit,
                                                                             glm::dvec3 chartSouthUnit) noexcept {
    if (prepared.sculptingWeight <= 1.0e-6) {
        return glm::dvec3{-prepared.macroGradientEast, 1.0, -prepared.macroGradientSouth};
    }
    glm::dvec3 gradient{-prepared.macroGradientEast * prepared.cosineSlope, prepared.cosineSlope,
                        -prepared.macroGradientSouth * prepared.cosineSlope};
    const double baseDistance = (elevationMeters - prepared.solidBedElevationMeters) * prepared.cosineSlope;
    if (prepared.talusWeight > 1.0e-3) {
        const double talusAttachment = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.95, std::abs(baseDistance));
        if (talusAttachment > 1.0e-4) {
            gradient -= (prepared.talusWeight * talusAttachment * volumetricMaximumTalusReliefMeters) *
                        evaluateAngularTalusRubbleGradient(
                            prepared.planetFixedSurfaceMeters, prepared.surfaceDirectionUnit, elevationMeters,
                            chartEastUnit, chartSouthUnit, prepared.planetSeed ^ 0xBB67AE8584CAA73BULL);
        }
    }
    return gradient;
}

// Evaluates unit Hermite normal at a sign-changing edge crossing: analytical span plane normals on detached 3D
// StratifiedMatterVolume overhangs/benches, analytical gradients on smooth bedrock/talus, and central 6-tap finite
// differences on multi-tile boundaries.
[[nodiscard]] inline glm::dvec3 evaluateVolumetricEdgeCrossingNormal(
    const VolumetricTerrainColumnGrid& columnGrid, const PreparedVolumetricColumn& baseColumn,
    glm::dvec3& crossingMetersInOut, glm::dvec3 startMeters, glm::dvec3 endMeters, double startDistance,
    double normalStepMeters, const HoistedColumnVerticalProjection* precomputedProjection = nullptr) noexcept {
    glm::dvec3 analyticalNormal{};
    if (tryResolveAnalyticalStratifiedEdgeCrossing(columnGrid, baseColumn, startMeters, endMeters, startDistance,
                                                   crossingMetersInOut, analyticalNormal)) {
        return analyticalNormal;
    }

    const auto sampleFastAtElevation = [&](const PreparedVolumetricColumn& column,
                                           const HoistedColumnVerticalProjection& projection,
                                           double elevationY) noexcept {
        return evaluatePreparedVolumetricSignedDistanceFast(column, projection,
                                                            buildHoistedElevationAngleBasis(elevationY));
    };
    glm::dvec3 gradient{};
    bool usedStratifiedOnlyFastPath = false;
    if (baseColumn.stratifiedContinuumTileCount > 0U) {
        const double radiusMeters = glm::length(baseColumn.planetFixedSurfaceMeters);
        if (std::isfinite(radiusMeters) && radiusMeters > 1.0) {
            const double inverseRadius = 1.0 / radiusMeters;
            double weightPlusX = 0.0;
            double weightMinusX = 0.0;
            double weightPlusZ = 0.0;
            double weightMinusZ = 0.0;
            double weightPlusY = 0.0;
            double weightMinusY = 0.0;
            const auto sampleStratifiedOnly = [&](double offsetEast, double offsetSouth, double elevationY,
                                                  double& weightOut) noexcept {
                const glm::dvec3 shiftedDirection =
                    (offsetEast == 0.0 && offsetSouth == 0.0)
                        ? baseColumn.surfaceDirectionUnit
                        : glm::normalize(baseColumn.surfaceDirectionUnit +
                                         (offsetEast * inverseRadius) * columnGrid.chartEastUnit +
                                         (offsetSouth * inverseRadius) * columnGrid.chartSouthUnit);
                return blendSignedDistanceWithStratifiedTiles(baseColumn.stratifiedContinuumTiles,
                                                              baseColumn.stratifiedContinuumTileCount, shiftedDirection,
                                                              elevationY, 0.0, &weightOut);
            };
            const double distancePlusEastMeters =
                sampleStratifiedOnly(normalStepMeters, 0.0, crossingMetersInOut.y, weightPlusX);
            const double distanceMinusEastMeters =
                sampleStratifiedOnly(-normalStepMeters, 0.0, crossingMetersInOut.y, weightMinusX);
            const double distancePlusElevationMeters =
                sampleStratifiedOnly(0.0, 0.0, crossingMetersInOut.y + normalStepMeters, weightPlusY);
            const double distanceMinusElevationMeters =
                sampleStratifiedOnly(0.0, 0.0, crossingMetersInOut.y - normalStepMeters, weightMinusY);
            const double distancePlusSouthMeters =
                sampleStratifiedOnly(0.0, normalStepMeters, crossingMetersInOut.y, weightPlusZ);
            const double distanceMinusSouthMeters =
                sampleStratifiedOnly(0.0, -normalStepMeters, crossingMetersInOut.y, weightMinusZ);
            constexpr double fullWeightThreshold = 1.0 - 1.0e-6;
            if (weightPlusX >= fullWeightThreshold && weightMinusX >= fullWeightThreshold &&
                weightPlusY >= fullWeightThreshold && weightMinusY >= fullWeightThreshold &&
                weightPlusZ >= fullWeightThreshold && weightMinusZ >= fullWeightThreshold) {
                gradient = glm::dvec3{distancePlusEastMeters - distanceMinusEastMeters,
                                      distancePlusElevationMeters - distanceMinusElevationMeters,
                                      distancePlusSouthMeters - distanceMinusSouthMeters};
                usedStratifiedOnlyFastPath = true;
            }
        }
    }
    if (usedStratifiedOnlyFastPath) {
    } else if (baseColumn.stratifiedContinuumTileCount > 0U) {
        const HoistedElevationAngleBasis crossingLevel = buildHoistedElevationAngleBasis(crossingMetersInOut.y);
        const auto sampleHorizontal = [&](double offsetEast, double offsetSouth) noexcept {
            const glm::dvec2 point{crossingMetersInOut.x + offsetEast, crossingMetersInOut.z + offsetSouth};
            PreparedVolumetricColumn neighbor =
                prepareVolumetricColumn(interpolateVolumetricTerrainColumn(columnGrid, point));
            mergeStratifiedTilePointers(neighbor.stratifiedContinuumTiles, neighbor.stratifiedContinuumTileCount,
                                        baseColumn.stratifiedContinuumTiles, baseColumn.stratifiedContinuumTileCount);
            return evaluatePreparedVolumetricSignedDistanceFast(
                neighbor, buildHoistedColumnVerticalProjection(neighbor), crossingLevel);
        };
        const HoistedColumnVerticalProjection fallbackProjection =
            precomputedProjection != nullptr ? *precomputedProjection
                                             : buildHoistedColumnVerticalProjection(baseColumn);
        gradient = glm::dvec3{
            sampleHorizontal(normalStepMeters, 0.0) - sampleHorizontal(-normalStepMeters, 0.0),
            sampleFastAtElevation(baseColumn, fallbackProjection, crossingMetersInOut.y + normalStepMeters) -
                sampleFastAtElevation(baseColumn, fallbackProjection, crossingMetersInOut.y - normalStepMeters),
            sampleHorizontal(0.0, normalStepMeters) - sampleHorizontal(0.0, -normalStepMeters),
        };
    } else if (baseColumn.hasThreeDimensionalLandArchetype &&
               baseColumn.archetypeThreeDimensionalDetailAmplitudeMeters > 1.0e-5) {
        const auto sampleLandDistance = [&](double offsetEast, double offsetSouth, double elevationY) noexcept {
            const glm::dvec3 shiftedWorld =
                baseColumn.planetFixedSurfaceMeters + offsetEast * columnGrid.chartEastUnit +
                offsetSouth * columnGrid.chartSouthUnit + baseColumn.surfaceDirectionUnit * elevationY;
            const double shiftedBedMeters = baseColumn.solidBedElevationMeters +
                                            offsetEast * baseColumn.macroGradientEast +
                                            offsetSouth * baseColumn.macroGradientSouth;
            const double baseDistance = (elevationY - shiftedBedMeters) * baseColumn.cosineSlope;
            return baseDistance + terrainArchetypes::evaluateArchetypeThreeDimensionalSignedDistanceDelta(
                                      core::Vector3Double{shiftedWorld.x, shiftedWorld.y, shiftedWorld.z}, elevationY,
                                      shiftedBedMeters, baseColumn.archetypeWorldContext,
                                      baseColumn.archetypeRegionalWeights,
                                      baseColumn.archetypeHorizontalFilterWidthMeters);
        };
        gradient = glm::dvec3{
            sampleLandDistance(normalStepMeters, 0.0, crossingMetersInOut.y) -
                sampleLandDistance(-normalStepMeters, 0.0, crossingMetersInOut.y),
            sampleLandDistance(0.0, 0.0, crossingMetersInOut.y + normalStepMeters) -
                sampleLandDistance(0.0, 0.0, crossingMetersInOut.y - normalStepMeters),
            sampleLandDistance(0.0, normalStepMeters, crossingMetersInOut.y) -
                sampleLandDistance(0.0, -normalStepMeters, crossingMetersInOut.y),
        };
    } else {
        gradient = evaluatePreparedVolumetricAnalyticalGradient(baseColumn, crossingMetersInOut.y,
                                                                columnGrid.chartEastUnit, columnGrid.chartSouthUnit);
        if (baseColumn.snowThicknessScaleMeters > 0.005) {
            const HoistedColumnVerticalProjection baseProjection =
                precomputedProjection != nullptr ? *precomputedProjection
                                                 : buildHoistedColumnVerticalProjection(baseColumn);
            const double upperDistance =
                sampleFastAtElevation(baseColumn, baseProjection, crossingMetersInOut.y + normalStepMeters);
            const double lowerDistance =
                sampleFastAtElevation(baseColumn, baseProjection, crossingMetersInOut.y - normalStepMeters);
            gradient.y = (upperDistance - lowerDistance) / (2.0 * normalStepMeters);
        }
    }

    const double lengthSquared = glm::dot(gradient, gradient);
    if (std::isfinite(lengthSquared) && lengthSquared >= dualContouring::minimumHermiteNormalLengthSquared) {
        return gradient / std::sqrt(lengthSquared);
    }
    const glm::dvec3 edgeDirection = glm::normalize(endMeters - startMeters);
    return dualContouring::isSignedDistanceSolid(startDistance) ? edgeDirection : -edgeDirection;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
