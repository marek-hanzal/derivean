#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricAnalyticalNormals.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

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
// differences on multi-tile boundaries, localized clay cracks, and glacier crevasses.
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
    if (baseColumn.stratifiedContinuumTileCount > 0U && baseColumn.clayCrackCarveDepthMeters <= 0.0 &&
        baseColumn.glacierCrevasseFraction <= 0.0) {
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
    } else if (baseColumn.clayCrackCarveDepthMeters > 0.0 || baseColumn.glacierCrevasseFraction > 0.0 ||
               baseColumn.stratifiedContinuumTileCount > 0U) {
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
        } else if (baseColumn.fractureActivity > 0.01) {
            const double baseDistance =
                (crossingMetersInOut.y - baseColumn.solidBedElevationMeters) * baseColumn.cosineSlope;
            if (baseDistance < 0.35 + normalStepMeters * baseColumn.cosineSlope) {
                const HoistedColumnVerticalProjection baseProjection =
                    precomputedProjection != nullptr ? *precomputedProjection
                                                     : buildHoistedColumnVerticalProjection(baseColumn);
                const auto sampleFractureOffset = [&](double elevationY) noexcept {
                    const double shiftedBase =
                        (elevationY - baseColumn.solidBedElevationMeters) * baseColumn.cosineSlope;
                    const double attachment = 1.0 - simulation::math::evaluateSmoothStep(-0.10, 0.35, shiftedBase);
                    if (attachment <= 1.0e-4) {
                        return 0.0;
                    }
                    const double verticalWarp = 0.22 * fastVolumetricSineRadians(0.38 * elevationY);
                    const double zeroAngle = verticalWarp * volumetricFractureInversePrimaryHalfPeriod;
                    const double oneAngle =
                        (0.45 * elevationY - 0.75 * verticalWarp) * volumetricFractureInverseConjugateHalfPeriod;
                    const double twoAngle =
                        (-0.35 * elevationY + 0.60 * verticalWarp) * volumetricFractureInverseTertiaryHalfPeriod;
                    const double primaryPhase =
                        std::abs(baseProjection.fractureAxisZeroSine * fastVolumetricCosineRadians(zeroAngle) +
                                 baseProjection.fractureAxisZeroCosine * fastVolumetricSineRadians(zeroAngle));
                    const double conjugatePhase =
                        std::abs(baseProjection.fractureAxisOneSine * fastVolumetricCosineRadians(oneAngle) +
                                 baseProjection.fractureAxisOneCosine * fastVolumetricSineRadians(oneAngle));
                    const double tertiaryPhase =
                        std::abs(baseProjection.fractureAxisTwoSine * fastVolumetricCosineRadians(twoAngle) +
                                 baseProjection.fractureAxisTwoCosine * fastVolumetricSineRadians(twoAngle));
                    const double cleftFactor = evaluatePlanetFixedFractureCleftFromPhases(
                        primaryPhase, conjugatePhase, tertiaryPhase, baseProjection.fractureWeightZero,
                        baseProjection.fractureWeightOne, baseProjection.fractureWeightTwo);
                    return (cleftFactor * baseColumn.fractureActivity * attachment) *
                           volumetricMaximumFractureCarveDepthMeters;
                };
                const double upperFracture = sampleFractureOffset(crossingMetersInOut.y + normalStepMeters);
                const double lowerFracture = sampleFractureOffset(crossingMetersInOut.y - normalStepMeters);
                gradient.y += (upperFracture - lowerFracture) / (2.0 * normalStepMeters);
            }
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
