#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// One-pass analytical 3D gradient of the planet-fixed volumetric bedrock/strata/talus shell for QEF normals.
[[nodiscard]] inline glm::dvec3 evaluatePreparedVolumetricAnalyticalGradient(
    const PreparedVolumetricColumn& prepared, double elevationMeters, glm::dvec3 chartEastUnit,
    glm::dvec3 chartSouthUnit, double stratigraphicOffsetGradientEast, double stratigraphicOffsetGradientSouth,
    const StratigraphicWaveTable* strataTable) noexcept {
    if (prepared.sculptingWeight <= 1.0e-6) {
        return glm::dvec3{-prepared.macroGradientEast, 1.0, -prepared.macroGradientSouth};
    }
    const glm::dvec3 baseGradient{-prepared.macroGradientEast * prepared.cosineSlope, prepared.cosineSlope,
                                  -prepared.macroGradientSouth * prepared.cosineSlope};
    glm::dvec3 gradient = baseGradient;
    const double baseDistance = (elevationMeters - prepared.solidBedElevationMeters) * prepared.cosineSlope;
    if (prepared.strataStrength > 1.0e-5) {
        const VolumetricAttachmentSample attachment = evaluateStrataAttachmentEnvelope(baseDistance, true);
        if (attachment.weight > 1.0e-6 || attachment.derivativePerMeter != 0.0) {
            const double foldPhase = 0.22 * elevationMeters + 0.35 * prepared.tectonicFoldWarpMeters;
            const double stratigraphicCoordinate = elevationMeters + prepared.beddingDipOffsetMeters +
                                                   prepared.tectonicFoldWarpMeters +
                                                   0.28 * fastVolumetricSineRadians(foldPhase);
            const EvaluatedStrataResponse strata = evaluateStrataResponseAtCoordinate(
                stratigraphicCoordinate, prepared.compositionBias, prepared.planetSeed, true, strataTable);
            const double lateralScale =
                computeStratigraphicLateralScaleMeters(prepared.strataStrength, strata.combinedWave);
            const double lateralDisplacementMeters = lateralScale * (strata.combinedWave / 1.25);
            const double projectedShiftMeters = lateralDisplacementMeters * prepared.sineSlope;
            gradient -= (projectedShiftMeters * attachment.derivativePerMeter) * baseGradient;
            const double factor =
                -((lateralScale / 1.25) * strata.combinedDerivative) * prepared.sineSlope * attachment.weight;
            gradient.y += factor * (1.0 + 0.28 * 0.22 * fastVolumetricCosineRadians(foldPhase));
            gradient.x += factor * stratigraphicOffsetGradientEast;
            gradient.z += factor * stratigraphicOffsetGradientSouth;
        }
    }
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

// Computes O(1) exact bilinear horizontal partial derivatives of (beddingDipOffsetMeters + tectonicFoldWarpMeters)
// directly from the integer grid edge endpoints and crossing fraction (bit-identical across shared brick seams).
[[nodiscard]] inline glm::dvec2 computeEdgeStratigraphicOffsetHorizontalGradient(
    const double* hoistedStratigraphicOffsets, std::uint32_t cornerCount, std::uint32_t startX, std::uint32_t startZ,
    std::uint32_t endX, std::uint32_t endZ, double crossingFraction, double inverseSpacing) noexcept {
    if (hoistedStratigraphicOffsets == nullptr || cornerCount < 2U || startX + 1U >= cornerCount ||
        startZ + 1U >= cornerCount) {
        return {0.0, 0.0};
    }
    const std::size_t row = static_cast<std::size_t>(startZ) * cornerCount + startX;
    const double offsetNorthWest = hoistedStratigraphicOffsets[row];
    const double offsetNorthEast = hoistedStratigraphicOffsets[row + 1U];
    const double offsetSouthWest = hoistedStratigraphicOffsets[row + cornerCount];
    if (startX == endX && startZ == endZ) {
        return {
            (offsetNorthEast - offsetNorthWest) * inverseSpacing,
            (offsetSouthWest - offsetNorthWest) * inverseSpacing,
        };
    }
    const double offsetSouthEast = hoistedStratigraphicOffsets[row + cornerCount + 1U];
    if (startZ == endZ) {
        return {
            (offsetNorthEast - offsetNorthWest) * inverseSpacing,
            ((1.0 - crossingFraction) * (offsetSouthWest - offsetNorthWest) +
             crossingFraction * (offsetSouthEast - offsetNorthEast)) *
                inverseSpacing,
        };
    }
    return {
        ((1.0 - crossingFraction) * (offsetNorthEast - offsetNorthWest) +
         crossingFraction * (offsetSouthEast - offsetSouthWest)) *
            inverseSpacing,
        (offsetSouthWest - offsetNorthWest) * inverseSpacing,
    };
}

// Evaluates unit Hermite normal at a sign-changing edge crossing: analytical 3D gradient on bedrock cliffs, central
// 6-tap column-grid finite differences on localized clay cracks & glacier crevasses (bit-exact across brick aprons).
[[nodiscard]] inline glm::dvec3 evaluateVolumetricEdgeCrossingNormal(
    const VolumetricTerrainColumnGrid& columnGrid, const PreparedVolumetricColumn& baseColumn,
    glm::dvec3 crossingMeters, glm::dvec3 startMeters, glm::dvec3 endMeters, double startDistance,
    double normalStepMeters, const StratigraphicWaveTable* strataTable, glm::dvec2 stratigraphicOffsetGradient,
    const HoistedColumnVerticalProjection* precomputedProjection = nullptr) noexcept {
    const auto sampleFastAtElevation = [&](const PreparedVolumetricColumn& column,
                                           const HoistedColumnVerticalProjection& projection,
                                           double elevationY) noexcept {
        return evaluatePreparedVolumetricSignedDistanceFast(column, projection,
                                                            buildHoistedElevationAngleBasis(elevationY), strataTable);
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
                sampleStratifiedOnly(normalStepMeters, 0.0, crossingMeters.y, weightPlusX);
            const double distanceMinusEastMeters =
                sampleStratifiedOnly(-normalStepMeters, 0.0, crossingMeters.y, weightMinusX);
            const double distancePlusElevationMeters =
                sampleStratifiedOnly(0.0, 0.0, crossingMeters.y + normalStepMeters, weightPlusY);
            const double distanceMinusElevationMeters =
                sampleStratifiedOnly(0.0, 0.0, crossingMeters.y - normalStepMeters, weightMinusY);
            const double distancePlusSouthMeters =
                sampleStratifiedOnly(0.0, normalStepMeters, crossingMeters.y, weightPlusZ);
            const double distanceMinusSouthMeters =
                sampleStratifiedOnly(0.0, -normalStepMeters, crossingMeters.y, weightMinusZ);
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
        const HoistedElevationAngleBasis crossingLevel = buildHoistedElevationAngleBasis(crossingMeters.y);
        const auto sampleHorizontal = [&](double offsetEast, double offsetSouth) noexcept {
            const glm::dvec2 point{crossingMeters.x + offsetEast, crossingMeters.z + offsetSouth};
            PreparedVolumetricColumn neighbor =
                prepareVolumetricColumn(interpolateVolumetricTerrainColumn(columnGrid, point));
            mergeStratifiedTilePointers(neighbor.stratifiedContinuumTiles, neighbor.stratifiedContinuumTileCount,
                                        baseColumn.stratifiedContinuumTiles, baseColumn.stratifiedContinuumTileCount);
            return evaluatePreparedVolumetricSignedDistanceFast(
                neighbor, buildHoistedColumnVerticalProjection(neighbor), crossingLevel, strataTable);
        };
        const HoistedColumnVerticalProjection fallbackProjection =
            precomputedProjection != nullptr ? *precomputedProjection
                                             : buildHoistedColumnVerticalProjection(baseColumn);
        gradient = glm::dvec3{
            sampleHorizontal(normalStepMeters, 0.0) - sampleHorizontal(-normalStepMeters, 0.0),
            sampleFastAtElevation(baseColumn, fallbackProjection, crossingMeters.y + normalStepMeters) -
                sampleFastAtElevation(baseColumn, fallbackProjection, crossingMeters.y - normalStepMeters),
            sampleHorizontal(0.0, normalStepMeters) - sampleHorizontal(0.0, -normalStepMeters),
        };
    } else {
        gradient = evaluatePreparedVolumetricAnalyticalGradient(
            baseColumn, crossingMeters.y, columnGrid.chartEastUnit, columnGrid.chartSouthUnit,
            stratigraphicOffsetGradient.x, stratigraphicOffsetGradient.y, strataTable);
        if (baseColumn.snowThicknessScaleMeters > 0.005) {
            const HoistedColumnVerticalProjection baseProjection =
                precomputedProjection != nullptr ? *precomputedProjection
                                                 : buildHoistedColumnVerticalProjection(baseColumn);
            const double upperDistance =
                sampleFastAtElevation(baseColumn, baseProjection, crossingMeters.y + normalStepMeters);
            const double lowerDistance =
                sampleFastAtElevation(baseColumn, baseProjection, crossingMeters.y - normalStepMeters);
            gradient.y = (upperDistance - lowerDistance) / (2.0 * normalStepMeters);
        } else if (baseColumn.fractureActivity > 0.01) {
            const double baseDistance =
                (crossingMeters.y - baseColumn.solidBedElevationMeters) * baseColumn.cosineSlope;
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
                const double upperFracture = sampleFractureOffset(crossingMeters.y + normalStepMeters);
                const double lowerFracture = sampleFractureOffset(crossingMeters.y - normalStepMeters);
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
