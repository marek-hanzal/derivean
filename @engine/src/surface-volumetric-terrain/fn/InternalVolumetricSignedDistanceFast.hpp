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

    const double baseDistance = elevationOffsetMeters * prepared.cosineSlope;
    double signedDistance = baseDistance + projection.constantSurfaceShiftMeters;
    double strataVerticalGradient = prepared.cosineSlope;
    const bool needsSnowDerivative = prepared.snowThicknessScaleMeters > 0.005;

    if (prepared.strataStrength > 1.0e-5) {
        const VolumetricAttachmentSample attachment =
            evaluateStrataAttachmentEnvelope(baseDistance, needsSnowDerivative);
        if (attachment.weight > 1.0e-6 || (needsSnowDerivative && attachment.derivativePerMeter != 0.0)) {
            const double verticalFoldWave =
                0.28 * fastVolumetricSineRadians(0.22 * elevationMeters + projection.foldPhaseHorizontalOffset);
            const double stratigraphicCoordinate =
                elevationMeters + projection.columnStratigraphicOffsetMeters + verticalFoldWave;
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
            const double lateralScale =
                combinedWave >= 0.0 ? volumetricMaximumCaprockProtrusionMeters : volumetricMaximumShaleRecessionMeters;
            const double lateralDisplacementMeters =
                std::clamp(prepared.strataStrength * lateralScale * (combinedWave / 1.25),
                           -volumetricMaximumShaleRecessionMeters, volumetricMaximumCaprockProtrusionMeters);
            const double projectedShiftMeters = lateralDisplacementMeters * prepared.sineSlope;
            signedDistance -= projectedShiftMeters * attachment.weight;
            if (needsSnowDerivative) {
                const double lateralSlopePerMeter =
                    prepared.strataStrength * (lateralScale / 1.25) * combinedDerivative;
                strataVerticalGradient =
                    prepared.cosineSlope * (1.0 - projectedShiftMeters * attachment.derivativePerMeter) -
                    lateralSlopePerMeter * prepared.sineSlope * attachment.weight;
            }
        }
    }

    if (prepared.fractureActivity > 1.0e-3) {
        const double fractureAttachment = 1.0 - simulation::math::evaluateSmoothStep(-0.10, 0.35, baseDistance);
        if (fractureAttachment > 1.0e-4) {
            constexpr double inversePrimaryHalfPeriod = std::numbers::pi / 4.8;
            constexpr double inverseConjugateHalfPeriod = std::numbers::pi / 6.2;
            const double primaryPhase = std::abs(
                fastVolumetricSineRadians((projection.fractureHorizontalCoordinateMeters + fractureVerticalWarpMeters) *
                                          inversePrimaryHalfPeriod));
            const double conjugatePhase = std::abs(
                fastVolumetricSineRadians((projection.conjugateHorizontalBaseMeters + conjugateVerticalOffsetMeters) *
                                          inverseConjugateHalfPeriod));
            const double cleftFactor =
                std::max(1.0 - simulation::math::evaluateSmoothStep(0.0, 0.22, primaryPhase),
                         0.85 * (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.20, conjugatePhase)));
            signedDistance += (cleftFactor * prepared.fractureActivity * fractureAttachment) *
                              volumetricMaximumFractureCarveDepthMeters;
        }
    }

    if (prepared.talusWeight > 1.0e-3) {
        const double talusAttachment = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.95, std::abs(baseDistance));
        if (talusAttachment > 1.0e-4) {
            const double waveOne =
                std::abs(fastVolumetricSineRadians(projection.talusPhaseHorizontalOne + 0.85 * elevationMeters));
            const double waveTwo =
                std::abs(fastVolumetricSineRadians(projection.talusPhaseHorizontalTwo + 1.05 * elevationMeters));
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

    return signedDistance;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
