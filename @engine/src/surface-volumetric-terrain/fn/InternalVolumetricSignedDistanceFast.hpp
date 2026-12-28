#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricPlanetBasis.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataSculpting.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataTable.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Elevation-constant sine/cosine pairs precomputed once per vertical Y slice (19 levels per brick) so 19^3 corner
// evaluations replace 4..6 periodic trigonometric calls per corner with exact angle-addition multiply-adds.
struct HoistedElevationAngleBasis {
    double elevationMeters = 0.0;
    double foldVerticalSine = 0.0;
    double foldVerticalCosine = 1.0;
    double fractureVerticalZeroSine = 0.0;
    double fractureVerticalZeroCosine = 1.0;
    double fractureVerticalOneSine = 0.0;
    double fractureVerticalOneCosine = 1.0;
    double fractureVerticalTwoSine = 0.0;
    double fractureVerticalTwoCosine = 1.0;
    double talusVerticalOneSine = 0.0;
    double talusVerticalOneCosine = 1.0;
    double talusVerticalTwoSine = 0.0;
    double talusVerticalTwoCosine = 1.0;
};

[[nodiscard]] inline HoistedElevationAngleBasis buildHoistedElevationAngleBasis(double elevationMeters) noexcept {
    const double verticalWarp = 0.22 * fastVolumetricSineRadians(0.38 * elevationMeters);
    const double conjugateOffset = 0.45 * elevationMeters - 0.75 * verticalWarp;
    const double tertiaryOffset = -0.35 * elevationMeters + 0.60 * verticalWarp;
    const double foldAngle = 0.22 * elevationMeters;
    const double zeroAngle = verticalWarp * volumetricFractureInversePrimaryHalfPeriod;
    const double oneAngle = conjugateOffset * volumetricFractureInverseConjugateHalfPeriod;
    const double twoAngle = tertiaryOffset * volumetricFractureInverseTertiaryHalfPeriod;
    const double talusOneAngle = 0.85 * elevationMeters;
    const double talusTwoAngle = 1.05 * elevationMeters;
    return HoistedElevationAngleBasis{
        .elevationMeters = elevationMeters,
        .foldVerticalSine = fastVolumetricSineRadians(foldAngle),
        .foldVerticalCosine = fastVolumetricCosineRadians(foldAngle),
        .fractureVerticalZeroSine = fastVolumetricSineRadians(zeroAngle),
        .fractureVerticalZeroCosine = fastVolumetricCosineRadians(zeroAngle),
        .fractureVerticalOneSine = fastVolumetricSineRadians(oneAngle),
        .fractureVerticalOneCosine = fastVolumetricCosineRadians(oneAngle),
        .fractureVerticalTwoSine = fastVolumetricSineRadians(twoAngle),
        .fractureVerticalTwoCosine = fastVolumetricCosineRadians(twoAngle),
        .talusVerticalOneSine = fastVolumetricSineRadians(talusOneAngle),
        .talusVerticalOneCosine = fastVolumetricCosineRadians(talusOneAngle),
        .talusVerticalTwoSine = fastVolumetricSineRadians(talusTwoAngle),
        .talusVerticalTwoCosine = fastVolumetricCosineRadians(talusTwoAngle),
    };
}

// Column-constant planet-fixed geometric and trigonometric projections precomputed once per column before sweeping Y.
struct HoistedColumnVerticalProjection {
    double columnStratigraphicOffsetMeters = 0.0;
    double foldPhaseSine = 0.0;
    double foldPhaseCosine = 1.0;
    double fractureAxisZeroSine = 0.0;
    double fractureAxisZeroCosine = 1.0;
    double fractureAxisOneSine = 0.0;
    double fractureAxisOneCosine = 1.0;
    double fractureAxisTwoSine = 0.0;
    double fractureAxisTwoCosine = 1.0;
    double fractureWeightZero = 0.0;
    double fractureWeightOne = 0.0;
    double fractureWeightTwo = 0.0;
    double talusPhaseOneSine = 0.0;
    double talusPhaseOneCosine = 1.0;
    double talusPhaseTwoSine = 0.0;
    double talusPhaseTwoCosine = 1.0;
    double constantSurfaceShiftMeters = 0.0;
};

[[nodiscard]] inline HoistedColumnVerticalProjection buildHoistedColumnVerticalProjection(
    const PreparedVolumetricColumn& prepared) noexcept {
    const double glacierShiftMeters =
        prepared.glacierEffectiveThicknessMeters > 0.02
            ? (prepared.glacierEffectiveThicknessMeters * std::max(0.25, prepared.cosineSlope))
            : 0.0;
    HoistedColumnVerticalProjection projection{
        .columnStratigraphicOffsetMeters = prepared.beddingDipOffsetMeters + prepared.tectonicFoldWarpMeters,
        .constantSurfaceShiftMeters = prepared.clayCrackCarveDepthMeters * prepared.cosineSlope - glacierShiftMeters,
    };
    if (prepared.sculptingWeight <= 1.0e-6) {
        return projection;
    }
    if (prepared.strataStrength > 1.0e-5) {
        const double foldPhaseHorizontal = 0.35 * prepared.tectonicFoldWarpMeters;
        projection.foldPhaseSine = fastVolumetricSineRadians(foldPhaseHorizontal);
        projection.foldPhaseCosine = fastVolumetricCosineRadians(foldPhaseHorizontal);
    }
    if (prepared.fractureActivity > 1.0e-3) {
        const VolumetricPlanetBasisProjection basis =
            projectPlanetFixedBasis(prepared.planetFixedSurfaceMeters, prepared.surfaceDirectionUnit);
        const double zeroAngle =
            (basis.axisZeroMeters + prepared.fractureHorizontalWarpMeters) * volumetricFractureInversePrimaryHalfPeriod;
        const double oneAngle = (basis.axisOneMeters - 0.75 * prepared.fractureHorizontalWarpMeters) *
                                volumetricFractureInverseConjugateHalfPeriod;
        const double twoAngle = (basis.axisTwoMeters + 0.60 * prepared.fractureHorizontalWarpMeters) *
                                volumetricFractureInverseTertiaryHalfPeriod;
        projection.fractureAxisZeroSine = fastVolumetricSineRadians(zeroAngle);
        projection.fractureAxisZeroCosine = fastVolumetricCosineRadians(zeroAngle);
        projection.fractureAxisOneSine = fastVolumetricSineRadians(oneAngle);
        projection.fractureAxisOneCosine = fastVolumetricCosineRadians(oneAngle);
        projection.fractureAxisTwoSine = fastVolumetricSineRadians(twoAngle);
        projection.fractureAxisTwoCosine = fastVolumetricCosineRadians(twoAngle);
        projection.fractureWeightZero = basis.weightZero;
        projection.fractureWeightOne = basis.weightOne;
        projection.fractureWeightTwo = basis.weightTwo;
    }
    if (prepared.talusWeight > 1.0e-3) {
        const std::uint64_t talusSeed = prepared.planetSeed ^ 0xBB67AE8584CAA73BULL;
        const double talusPhaseOne = glm::dot(prepared.planetFixedSurfaceMeters, volumetricTalusCleavageVectorOne) +
                                     static_cast<double>(talusSeed & 0xFFFFULL) * 0.0001;
        const double talusPhaseTwo = glm::dot(prepared.planetFixedSurfaceMeters, volumetricTalusCleavageVectorTwo) +
                                     static_cast<double>((talusSeed >> 16U) & 0xFFFFULL) * 0.0001;
        projection.talusPhaseOneSine = fastVolumetricSineRadians(talusPhaseOne);
        projection.talusPhaseOneCosine = fastVolumetricCosineRadians(talusPhaseOne);
        projection.talusPhaseTwoSine = fastVolumetricSineRadians(talusPhaseTwo);
        projection.talusPhaseTwoCosine = fastVolumetricCosineRadians(talusPhaseTwo);
    }
    return projection;
}

// Fast scalar-only signed distance evaluator matching evaluatePreparedVolumetricLayers().signedDistanceMeters without
// allocating or evaluating per-corner periodic trigonometry during the 19^3 Dual Contouring corner sweep.
[[nodiscard]] inline double evaluatePreparedVolumetricSignedDistanceFast(
    const PreparedVolumetricColumn& prepared, const HoistedColumnVerticalProjection& projection,
    const HoistedElevationAngleBasis& level, const StratigraphicWaveTable* strataTable) noexcept {
    const double elevationOffsetMeters = level.elevationMeters - prepared.solidBedElevationMeters;
    if (prepared.sculptingWeight <= 1.0e-6) {
        return blendSignedDistanceWithStratifiedTiles(
            prepared.stratifiedContinuumTiles, prepared.stratifiedContinuumTileCount, prepared.surfaceDirectionUnit,
            level.elevationMeters, elevationOffsetMeters);
    }

    const double baseDistance = elevationOffsetMeters * prepared.cosineSlope;
    double signedDistance = baseDistance + projection.constantSurfaceShiftMeters;
    double strataVerticalGradient = prepared.cosineSlope;
    const bool needsSnowDerivative = prepared.snowThicknessScaleMeters > 0.005;

    if (prepared.strataStrength > 1.0e-5) {
        const VolumetricAttachmentSample attachment =
            evaluateStrataAttachmentEnvelope(baseDistance, needsSnowDerivative);
        if (attachment.weight > 1.0e-6 || (needsSnowDerivative && attachment.derivativePerMeter != 0.0)) {
            const double verticalFoldWave = 0.28 * (level.foldVerticalSine * projection.foldPhaseCosine +
                                                    level.foldVerticalCosine * projection.foldPhaseSine);
            const double stratigraphicCoordinate =
                level.elevationMeters + projection.columnStratigraphicOffsetMeters + verticalFoldWave;
            double combinedWave = 0.0;
            double combinedDerivative = 0.0;
            if (strataTable != nullptr && strataTable->valid) {
                if (needsSnowDerivative) {
                    const StratigraphicTableEntry entry = strataTable->sample(stratigraphicCoordinate);
                    const double biasedWave = static_cast<double>(entry.rawWave) + prepared.compositionBias;
                    combinedWave = shapeAperiodicStratigraphicWave(biasedWave);
                    combinedDerivative =
                        shapeAperiodicStratigraphicSlope(biasedWave, static_cast<double>(entry.rawDerivative));
                } else {
                    combinedWave = strataTable->sampleCombinedWave(stratigraphicCoordinate, prepared.compositionBias);
                }
            } else {
                const EvaluatedStrataResponse strata =
                    evaluateStrataResponseAtCoordinate(stratigraphicCoordinate, prepared.compositionBias,
                                                       prepared.planetSeed, needsSnowDerivative, nullptr);
                combinedWave = strata.combinedWave;
                combinedDerivative = strata.combinedDerivative;
            }
            const double lateralScale = computeStratigraphicLateralScaleMeters(prepared.strataStrength, combinedWave);
            const double lateralDisplacementMeters = lateralScale * (combinedWave / 1.25);
            const double projectedShiftMeters = lateralDisplacementMeters * prepared.sineSlope;
            signedDistance -= projectedShiftMeters * attachment.weight;
            if (needsSnowDerivative) {
                const double lateralSlopePerMeter = (lateralScale / 1.25) * combinedDerivative;
                strataVerticalGradient =
                    prepared.cosineSlope * (1.0 - projectedShiftMeters * attachment.derivativePerMeter) -
                    lateralSlopePerMeter * prepared.sineSlope * attachment.weight;
            }
        }
    }

    if (prepared.fractureActivity > 1.0e-3 && baseDistance < 0.35) {
        const double fractureAttachment = 1.0 - simulation::math::evaluateSmoothStep(-0.10, 0.35, baseDistance);
        if (fractureAttachment > 1.0e-4) {
            const double primaryPhase = std::abs(projection.fractureAxisZeroSine * level.fractureVerticalZeroCosine +
                                                 projection.fractureAxisZeroCosine * level.fractureVerticalZeroSine);
            const double conjugatePhase = std::abs(projection.fractureAxisOneSine * level.fractureVerticalOneCosine +
                                                   projection.fractureAxisOneCosine * level.fractureVerticalOneSine);
            const double tertiaryPhase = std::abs(projection.fractureAxisTwoSine * level.fractureVerticalTwoCosine +
                                                  projection.fractureAxisTwoCosine * level.fractureVerticalTwoSine);
            const double cleftFactor = evaluatePlanetFixedFractureCleftFromPhases(
                primaryPhase, conjugatePhase, tertiaryPhase, projection.fractureWeightZero,
                projection.fractureWeightOne, projection.fractureWeightTwo);
            signedDistance += (cleftFactor * prepared.fractureActivity * fractureAttachment) *
                              volumetricMaximumFractureCarveDepthMeters;
        }
    }

    if (prepared.talusWeight > 1.0e-3 && std::abs(baseDistance) < 0.95) {
        const double talusAttachment = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.95, std::abs(baseDistance));
        if (talusAttachment > 1.0e-4) {
            const double waveOne = std::abs(projection.talusPhaseOneSine * level.talusVerticalOneCosine +
                                            projection.talusPhaseOneCosine * level.talusVerticalOneSine);
            const double waveTwo = std::abs(projection.talusPhaseTwoSine * level.talusVerticalTwoCosine +
                                            projection.talusPhaseTwoCosine * level.talusVerticalTwoSine);
            const double facet = 1.0 - 0.5 * (waveOne + waveTwo);
            const double clastRelief = std::clamp(facet * facet, 0.0, 1.0);
            signedDistance -=
                prepared.talusWeight * talusAttachment * (0.08 + volumetricMaximumTalusReliefMeters * clastRelief);
        }
    }

    if (needsSnowDerivative) {
        const double gradientLength = std::sqrt(std::max(1.0e-6, (1.0 - prepared.cosineSlope * prepared.cosineSlope) +
                                                                     strataVerticalGradient * strataVerticalGradient));
        const double rockUpwardNormalEstimate = std::clamp(strataVerticalGradient / gradientLength, -1.0, 1.0);
        const double snowReposeWeight = simulation::math::evaluateSmoothStep(
            volumetricSnowSheddingLowerUpwardNormal, volumetricSnowSheddingUpperUpwardNormal, rockUpwardNormalEstimate);
        const double snowAttachment =
            1.0 - simulation::math::evaluateSmoothStep(0.10, 1.05, std::max(0.0, signedDistance));
        const double snowLayerThicknessMeters = prepared.snowThicknessScaleMeters * snowReposeWeight * snowAttachment;
        if (snowLayerThicknessMeters > 0.005) {
            signedDistance -= snowLayerThicknessMeters * std::max(0.35, rockUpwardNormalEstimate);
        }
    }

    return blendSignedDistanceWithStratifiedTiles(prepared.stratifiedContinuumTiles,
                                                  prepared.stratifiedContinuumTileCount, prepared.surfaceDirectionUnit,
                                                  level.elevationMeters, signedDistance);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
