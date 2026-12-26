#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataTable.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Column-constant geometric projections precomputed once per (east, south) column before sweeping vertical Y levels.
struct HoistedColumnVerticalProjection {
    double columnStratigraphicOffsetMeters = 0.0;
    double foldPhaseHorizontalOffset = 0.0;
    double fractureHorizontalCoordinateMeters = 0.0;
    double conjugateHorizontalBaseMeters = 0.0;
    double talusPhaseHorizontalOne = 0.0;
    double talusPhaseHorizontalTwo = 0.0;
    double constantSurfaceShiftMeters = 0.0;
};

[[nodiscard]] inline HoistedColumnVerticalProjection buildHoistedColumnVerticalProjection(
    const PreparedVolumetricColumn& prepared, double chartEastMeters, double chartSouthMeters) noexcept {
    constexpr double conjugateCosine = 0.4694715627858908;
    constexpr double conjugateSine = 0.8829475928589270;
    const double crossStrikeMeters = chartEastMeters * (-prepared.strikeSouth) + chartSouthMeters * prepared.strikeEast;
    const double alongStrikeMeters = chartEastMeters * prepared.strikeEast + chartSouthMeters * prepared.strikeSouth;
    const std::uint64_t talusSeed = prepared.planetSeed ^ 0xBB67AE8584CAA73BULL;
    const double talusSeedPhaseOne = static_cast<double>(talusSeed & 0xFFFFULL) * 0.0001;
    const double talusSeedPhaseTwo = static_cast<double>((talusSeed >> 16U) & 0xFFFFULL) * 0.0001;
    const double glacierShiftMeters =
        prepared.glacierEffectiveThicknessMeters > 0.02
            ? (prepared.glacierEffectiveThicknessMeters * std::max(0.25, prepared.cosineSlope))
            : 0.0;
    return HoistedColumnVerticalProjection{
        .columnStratigraphicOffsetMeters =
            crossStrikeMeters * prepared.tangentBeddingDip + prepared.tectonicFoldWarpMeters,
        .foldPhaseHorizontalOffset = 0.35 * prepared.tectonicFoldWarpMeters,
        .fractureHorizontalCoordinateMeters = crossStrikeMeters + prepared.fractureHorizontalWarpMeters,
        .conjugateHorizontalBaseMeters = alongStrikeMeters * conjugateCosine + crossStrikeMeters * conjugateSine -
                                         0.75 * prepared.fractureHorizontalWarpMeters,
        .talusPhaseHorizontalOne = 1.15 * chartEastMeters - 0.95 * chartSouthMeters + talusSeedPhaseOne,
        .talusPhaseHorizontalTwo = -0.90 * chartEastMeters + 1.10 * chartSouthMeters + talusSeedPhaseTwo,
        .constantSurfaceShiftMeters = prepared.clayCrackCarveDepthMeters * prepared.cosineSlope - glacierShiftMeters,
    };
}

// Fast scalar-only signed distance evaluator matching evaluatePreparedVolumetricLayers().signedDistanceMeters without
// allocating or populating per-vertex metadata fields during the 19^3 Dual Contouring corner sweep.
[[nodiscard]] inline double evaluatePreparedVolumetricSignedDistanceFast(
    const PreparedVolumetricColumn& prepared, const HoistedColumnVerticalProjection& projection, double elevationMeters,
    double fractureVerticalWarpMeters, double conjugateVerticalOffsetMeters,
    const StratigraphicWaveTable* strataTable) noexcept {
    const double elevationOffsetMeters = elevationMeters - prepared.solidBedElevationMeters;
    if (prepared.sculptingWeight <= 1.0e-6) {
        return elevationOffsetMeters;
    }

    double signedDistance = elevationOffsetMeters * prepared.cosineSlope + projection.constantSurfaceShiftMeters;
    double lateralSlopePerMeter = 0.0;
    const bool needsSnowDerivative = prepared.snowThicknessScaleMeters > 0.005;

    if (prepared.strataStrength > 1.0e-5) {
        const double verticalFoldWave =
            0.28 * fastVolumetricSineRadians(0.22 * elevationMeters + projection.foldPhaseHorizontalOffset);
        const double stratigraphicCoordinate =
            elevationMeters + projection.columnStratigraphicOffsetMeters + verticalFoldWave;
        double combinedWave = 0.0;
        double combinedDerivative = 0.0;
        if (strataTable != nullptr && strataTable->valid) {
            if (needsSnowDerivative) {
                const StratigraphicTableEntry entry = strataTable->sample(stratigraphicCoordinate);
                const double rawWave = static_cast<double>(entry.rawWave) + prepared.compositionBias;
                combinedWave = std::clamp(0.55 * rawWave + 0.45 * static_cast<double>(entry.shelfWave), -1.25, 1.25);
                combinedDerivative = static_cast<double>(entry.combinedDerivative);
            } else {
                combinedWave = strataTable->sampleCombinedWave(stratigraphicCoordinate, prepared.compositionBias);
            }
        } else {
            const EvaluatedStrataResponse strata = evaluateStrataResponseAtCoordinate(
                stratigraphicCoordinate, prepared.compositionBias, prepared.planetSeed, needsSnowDerivative, nullptr);
            combinedWave = strata.combinedWave;
            combinedDerivative = strata.combinedDerivative;
        }
        const double lateralScale =
            combinedWave >= 0.0 ? volumetricMaximumCaprockProtrusionMeters : volumetricMaximumShaleRecessionMeters;
        const double lateralDisplacementMeters =
            std::clamp(prepared.strataStrength * lateralScale * (combinedWave / 1.25),
                       -volumetricMaximumShaleRecessionMeters, volumetricMaximumCaprockProtrusionMeters);
        signedDistance -= lateralDisplacementMeters * prepared.sineSlope;
        if (needsSnowDerivative) {
            lateralSlopePerMeter = prepared.strataStrength * (lateralScale / 1.25) * combinedDerivative;
        }
    }

    if (prepared.fractureActivity > 1.0e-3) {
        constexpr double inversePrimaryHalfPeriod = std::numbers::pi / 4.8;
        constexpr double inverseConjugateHalfPeriod = std::numbers::pi / 6.2;
        const double primaryPhase = std::abs(fastVolumetricSineRadians(
            (projection.fractureHorizontalCoordinateMeters + fractureVerticalWarpMeters) * inversePrimaryHalfPeriod));
        const double conjugatePhase = std::abs(fastVolumetricSineRadians(
            (projection.conjugateHorizontalBaseMeters + conjugateVerticalOffsetMeters) * inverseConjugateHalfPeriod));
        const double cleftFactor =
            std::max(1.0 - simulation::math::evaluateSmoothStep(0.0, 0.22, primaryPhase),
                     0.85 * (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.20, conjugatePhase)));
        signedDistance += (cleftFactor * prepared.fractureActivity) * volumetricMaximumFractureCarveDepthMeters;
    }

    if (prepared.talusWeight > 1.0e-3) {
        const double waveOne =
            std::abs(fastVolumetricSineRadians(projection.talusPhaseHorizontalOne + 0.85 * elevationMeters));
        const double waveTwo =
            std::abs(fastVolumetricSineRadians(projection.talusPhaseHorizontalTwo + 1.05 * elevationMeters));
        const double facet = 1.0 - 0.5 * (waveOne + waveTwo);
        const double clastRelief = std::clamp(facet * facet, 0.0, 1.0);
        signedDistance -= prepared.talusWeight * (0.08 + volumetricMaximumTalusReliefMeters * clastRelief);
    }

    if (needsSnowDerivative) {
        const double verticalGradient = prepared.cosineSlope - lateralSlopePerMeter * prepared.sineSlope;
        const double gradientLength = std::sqrt(std::max(1.0e-6, (1.0 - prepared.cosineSlope * prepared.cosineSlope) +
                                                                     verticalGradient * verticalGradient));
        const double rockUpwardNormalEstimate = std::clamp(verticalGradient / gradientLength, -1.0, 1.0);
        const double snowReposeWeight = simulation::math::evaluateSmoothStep(
            volumetricSnowSheddingLowerUpwardNormal, volumetricSnowSheddingUpperUpwardNormal, rockUpwardNormalEstimate);
        const double snowLayerThicknessMeters = prepared.snowThicknessScaleMeters * snowReposeWeight;
        if (snowLayerThicknessMeters > 0.005) {
            signedDistance -= snowLayerThicknessMeters * std::max(0.35, rockUpwardNormalEstimate);
        }
    }

    return signedDistance;
}

// One-pass analytical 3D gradient of the volumetric bedrock/strata/talus shell for zero-extra-evaluation QEF normals.
[[nodiscard]] inline glm::dvec3 evaluatePreparedVolumetricAnalyticalGradient(
    const PreparedVolumetricColumn& prepared, glm::dvec3 pointChartMeters,
    const StratigraphicWaveTable* strataTable) noexcept {
    if (prepared.sculptingWeight <= 1.0e-6) {
        return glm::dvec3{-prepared.macroGradientEast, 1.0, -prepared.macroGradientSouth};
    }
    glm::dvec3 gradient{-prepared.macroGradientEast * prepared.cosineSlope, prepared.cosineSlope,
                        -prepared.macroGradientSouth * prepared.cosineSlope};
    if (prepared.strataStrength > 1.0e-5) {
        const double crossStrike =
            pointChartMeters.x * (-prepared.strikeSouth) + pointChartMeters.z * prepared.strikeEast;
        const double foldPhase = 0.22 * pointChartMeters.y + 0.35 * prepared.tectonicFoldWarpMeters;
        const double stratigraphicCoordinate = pointChartMeters.y + crossStrike * prepared.tangentBeddingDip +
                                               prepared.tectonicFoldWarpMeters +
                                               0.28 * fastVolumetricSineRadians(foldPhase);
        const EvaluatedStrataResponse strata = evaluateStrataResponseAtCoordinate(
            stratigraphicCoordinate, prepared.compositionBias, prepared.planetSeed, true, strataTable);
        const double lateralScale = strata.combinedWave >= 0.0 ? volumetricMaximumCaprockProtrusionMeters
                                                               : volumetricMaximumShaleRecessionMeters;
        const double factor =
            -(prepared.strataStrength * (lateralScale / 1.25) * strata.combinedDerivative) * prepared.sineSlope;
        gradient.x += factor * (-prepared.strikeSouth * prepared.tangentBeddingDip);
        gradient.y += factor * (1.0 + 0.28 * 0.22 * fastVolumetricCosineRadians(foldPhase));
        gradient.z += factor * (prepared.strikeEast * prepared.tangentBeddingDip);
    }
    if (prepared.talusWeight > 1.0e-3) {
        gradient -= (prepared.talusWeight * volumetricMaximumTalusReliefMeters) *
                    evaluateAngularTalusRubbleGradient(pointChartMeters, prepared.planetSeed ^ 0xBB67AE8584CAA73BULL);
    }
    return gradient;
}

// Evaluates the unit Hermite normal at a sign-changing grid edge crossing, using analytical 3D gradients on bedrock
// cliffs and fast column-hoisted finite differences on localized clay desiccation cracks and glacier crevasses.
[[nodiscard]] inline glm::dvec3 evaluateVolumetricEdgeCrossingNormal(
    const PreparedVolumetricColumn& baseColumn, glm::dvec3 crossingMeters, glm::dvec3 startMeters, glm::dvec3 endMeters,
    double startDistance, double normalStepMeters, const StratigraphicWaveTable* strataTable) noexcept {
    glm::dvec3 gradient{};
    if (baseColumn.clayCrackCarveDepthMeters > 0.0 || baseColumn.glacierCrevasseFraction > 0.0) {
        PreparedVolumetricColumn eastColumn = baseColumn;
        eastColumn.solidBedElevationMeters += normalStepMeters * baseColumn.macroGradientEast;
        PreparedVolumetricColumn southColumn = baseColumn;
        southColumn.solidBedElevationMeters += normalStepMeters * baseColumn.macroGradientSouth;
        const double crossingWarp = 0.22 * fastVolumetricSineRadians(0.38 * crossingMeters.y);
        const double crossingConjugate = 0.45 * crossingMeters.y - 0.75 * crossingWarp;
        const double liftedY = crossingMeters.y + normalStepMeters;
        const double liftedWarp = 0.22 * fastVolumetricSineRadians(0.38 * liftedY);
        const double liftedConjugate = 0.45 * liftedY - 0.75 * liftedWarp;
        gradient = glm::dvec3{
            evaluatePreparedVolumetricSignedDistanceFast(
                eastColumn,
                buildHoistedColumnVerticalProjection(eastColumn, crossingMeters.x + normalStepMeters, crossingMeters.z),
                crossingMeters.y, crossingWarp, crossingConjugate, strataTable),
            evaluatePreparedVolumetricSignedDistanceFast(
                baseColumn, buildHoistedColumnVerticalProjection(baseColumn, crossingMeters.x, crossingMeters.z),
                liftedY, liftedWarp, liftedConjugate, strataTable),
            evaluatePreparedVolumetricSignedDistanceFast(
                southColumn,
                buildHoistedColumnVerticalProjection(southColumn, crossingMeters.x,
                                                     crossingMeters.z + normalStepMeters),
                crossingMeters.y, crossingWarp, crossingConjugate, strataTable),
        };
    } else {
        gradient = evaluatePreparedVolumetricAnalyticalGradient(baseColumn, crossingMeters, strataTable);
    }

    const double lengthSquared = glm::dot(gradient, gradient);
    if (std::isfinite(lengthSquared) && lengthSquared >= dualContouring::minimumHermiteNormalLengthSquared) {
        return gradient / std::sqrt(lengthSquared);
    }
    const glm::dvec3 edgeDirection = glm::normalize(endMeters - startMeters);
    return dualContouring::isSignedDistanceSolid(startDistance) ? edgeDirection : -edgeDirection;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
