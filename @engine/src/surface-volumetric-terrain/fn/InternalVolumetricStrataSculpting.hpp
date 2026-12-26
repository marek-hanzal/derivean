#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricColumnPrepare.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStrataTable.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"

#include <algorithm>
#include <cmath>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

struct VolumetricTerrainLayerBreakdown {
    double signedDistanceMeters = 1.0;
    double stratigraphicCoordinateMeters = 0.0;
    double bedResistance = 0.5;
    double stratigraphicBandPhase = 0.5;
    double cliffWeight = 0.0;
    double fractureCarveWeight = 0.0;
    double talusWeight = 0.0;
    double effectiveSoilThicknessMeters = 0.0;
    double depthBelowSoilTopMeters = 0.0;
    double crackCarveFraction = 0.0;
    double glacierThicknessMeters = 0.0;
    double glacierCrevasseFraction = 0.0;
    double snowLayerThicknessMeters = 0.0;
    double depthBelowSnowTopMeters = 0.0;
    double rockUpwardNormalEstimate = 1.0;
};

struct EvaluatedStrataResponse {
    double combinedWave = 0.0;
    double laminaWave = 0.0;
    double combinedDerivative = 0.0;
};

[[nodiscard]] inline EvaluatedStrataResponse evaluateStrataResponseAtCoordinate(
    double stratigraphicCoordinate, double compositionBias, std::uint64_t planetSeed, bool needsDerivative,
    const StratigraphicWaveTable* strataTable) noexcept {
    if (strataTable != nullptr && strataTable->valid) {
        const StratigraphicTableEntry entry = strataTable->sample(stratigraphicCoordinate);
        const double biasedWave = static_cast<double>(entry.rawWave) + compositionBias;
        return EvaluatedStrataResponse{
            .combinedWave = shapeAperiodicStratigraphicWave(biasedWave),
            .laminaWave = static_cast<double>(entry.laminaWave),
            .combinedDerivative =
                needsDerivative ? shapeAperiodicStratigraphicSlope(biasedWave, static_cast<double>(entry.rawDerivative))
                                : 0.0,
        };
    }

    const StratigraphicWaveSample majorWave = evaluateAlternatingFormationWaveWithDerivative(
        stratigraphicCoordinate, 3.8, 3.0, planetSeed ^ 0x4A19C3E7B5D20111ULL);
    const StratigraphicWaveSample mediumWave =
        evaluateStratigraphicWaveWithDerivative(stratigraphicCoordinate, 7.6, planetSeed ^ 0x8F2B6D14E39A0222ULL, 1.6);
    const StratigraphicWaveSample laminaWave =
        evaluateStratigraphicWaveWithDerivative(stratigraphicCoordinate, 1.8, planetSeed ^ 0xC5E17A89043F0333ULL, 1.0);
    const double biasedWave =
        0.58 * majorWave.value + 0.30 * mediumWave.value + 0.12 * laminaWave.value + compositionBias;
    double combinedDerivative = 0.0;
    if (needsDerivative) {
        const double rawDerivative = 0.58 * majorWave.derivativePerMeter + 0.30 * mediumWave.derivativePerMeter +
                                     0.12 * laminaWave.derivativePerMeter;
        combinedDerivative = shapeAperiodicStratigraphicSlope(biasedWave, rawDerivative);
    }
    return EvaluatedStrataResponse{
        .combinedWave = shapeAperiodicStratigraphicWave(biasedWave),
        .laminaWave = laminaWave.value,
        .combinedDerivative = combinedDerivative,
    };
}

[[nodiscard]] inline VolumetricTerrainLayerBreakdown evaluatePreparedVolumetricLayers(
    const PreparedVolumetricColumn& prepared, glm::dvec3 pointChartMeters, bool computeMetadata = true,
    const StratigraphicWaveTable* strataTable = nullptr) noexcept {
    VolumetricTerrainLayerBreakdown layers{};
    const double elevationOffsetMeters = pointChartMeters.y - prepared.solidBedElevationMeters;
    if (prepared.sculptingWeight <= 1.0e-6) {
        layers.signedDistanceMeters = elevationOffsetMeters;
        layers.rockUpwardNormalEstimate = prepared.cosineSlope;
        return layers;
    }

    const double crossStrikeMeters =
        pointChartMeters.x * (-prepared.strikeSouth) + pointChartMeters.z * prepared.strikeEast;
    const double alongStrikeMeters =
        pointChartMeters.x * prepared.strikeEast + pointChartMeters.z * prepared.strikeSouth;

    const double baseDistance = elevationOffsetMeters * prepared.cosineSlope;
    double signedDistance = baseDistance;
    double strataVerticalGradient = prepared.cosineSlope;
    const bool needsStratigraphy = prepared.strataStrength > 1.0e-5 || computeMetadata;
    const bool needsSlopeDerivative = prepared.snowThicknessScaleMeters > 0.005 || computeMetadata;

    if (needsStratigraphy) {
        const double verticalFoldWave =
            0.28 * fastVolumetricSineRadians(0.22 * pointChartMeters.y + 0.35 * prepared.tectonicFoldWarpMeters);
        const double stratigraphicCoordinate = pointChartMeters.y + crossStrikeMeters * prepared.tangentBeddingDip +
                                               prepared.tectonicFoldWarpMeters + verticalFoldWave;
        layers.stratigraphicCoordinateMeters = stratigraphicCoordinate;
        const EvaluatedStrataResponse strata =
            evaluateStrataResponseAtCoordinate(stratigraphicCoordinate, prepared.compositionBias, prepared.planetSeed,
                                               needsSlopeDerivative && prepared.strataStrength > 1.0e-5, strataTable);

        layers.bedResistance = std::clamp(0.5 + 0.45 * strata.combinedWave, 0.0, 1.0);
        layers.stratigraphicBandPhase =
            std::clamp(0.5 + 0.44 * strata.combinedWave + 0.14 * strata.laminaWave, 0.0, 1.0);
        layers.cliffWeight = prepared.cliffWeight;

        const VolumetricAttachmentSample attachment =
            evaluateStrataAttachmentEnvelope(baseDistance, needsSlopeDerivative);
        const double lateralScale = strata.combinedWave >= 0.0 ? volumetricMaximumCaprockProtrusionMeters
                                                               : volumetricMaximumShaleRecessionMeters;
        const double lateralDisplacementMeters =
            std::clamp(prepared.strataStrength * lateralScale * (strata.combinedWave / 1.25),
                       -volumetricMaximumShaleRecessionMeters, volumetricMaximumCaprockProtrusionMeters);
        const double projectedShiftMeters = lateralDisplacementMeters * prepared.sineSlope;
        signedDistance -= projectedShiftMeters * attachment.weight;
        if (needsSlopeDerivative && prepared.strataStrength > 1.0e-5) {
            const double lateralSlopePerMeter =
                prepared.strataStrength * (lateralScale / 1.25) * strata.combinedDerivative;
            strataVerticalGradient =
                prepared.cosineSlope * (1.0 - projectedShiftMeters * attachment.derivativePerMeter) -
                lateralSlopePerMeter * prepared.sineSlope * attachment.weight;
        }
    }

    if (prepared.fractureActivity > 1.0e-3) {
        // Confine tectonic joint carving to the bedrock body so fractures never slice protruding caprock tips off.
        const double fractureAttachment = 1.0 - simulation::math::evaluateSmoothStep(-0.10, 0.35, baseDistance);
        if (fractureAttachment > 1.0e-4) {
            const double jointWarp =
                prepared.fractureHorizontalWarpMeters + 0.22 * fastVolumetricSineRadians(0.38 * pointChartMeters.y);
            constexpr double conjugateCosine = 0.4694715627858908;
            constexpr double conjugateSine = 0.8829475928589270;
            const double conjugateCoordinate =
                alongStrikeMeters * conjugateCosine + crossStrikeMeters * conjugateSine + 0.45 * pointChartMeters.y;
            const double primaryPhase =
                std::abs(fastVolumetricSineRadians((crossStrikeMeters + jointWarp) * (std::numbers::pi / 4.8)));
            const double conjugatePhase = std::abs(
                fastVolumetricSineRadians((conjugateCoordinate - 0.75 * jointWarp) * (std::numbers::pi / 6.2)));
            const double cleftFactor =
                std::max(1.0 - simulation::math::evaluateSmoothStep(0.0, 0.22, primaryPhase),
                         0.85 * (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.20, conjugatePhase)));
            layers.fractureCarveWeight = cleftFactor * prepared.fractureActivity * fractureAttachment;
            signedDistance += layers.fractureCarveWeight * volumetricMaximumFractureCarveDepthMeters;
        }
    }

    layers.talusWeight = prepared.talusWeight;
    if (prepared.talusWeight > 1.0e-3) {
        const double talusAttachment = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.95, std::abs(baseDistance));
        if (talusAttachment > 1.0e-4) {
            const double clastRelief =
                evaluateAngularTalusRubbleField(pointChartMeters, prepared.planetSeed ^ 0xBB67AE8584CAA73BULL);
            signedDistance -=
                prepared.talusWeight * talusAttachment * (0.08 + volumetricMaximumTalusReliefMeters * clastRelief);
        }
    }

    layers.effectiveSoilThicknessMeters = prepared.effectiveSoilThicknessMeters;
    layers.depthBelowSoilTopMeters = std::max(0.0, prepared.solidBedElevationMeters - pointChartMeters.y);
    layers.crackCarveFraction = prepared.clayCrackCarveFraction;
    if (prepared.clayCrackCarveDepthMeters > 0.0) {
        signedDistance += prepared.clayCrackCarveDepthMeters * prepared.cosineSlope;
    }

    layers.glacierThicknessMeters = prepared.glacierThicknessMeters;
    layers.glacierCrevasseFraction = prepared.glacierCrevasseFraction;
    if (prepared.glacierEffectiveThicknessMeters > 0.02) {
        signedDistance -= prepared.glacierEffectiveThicknessMeters * std::max(0.25, prepared.cosineSlope);
    }

    if (prepared.snowThicknessScaleMeters > 0.005) {
        const double gradientLength = std::sqrt(std::max(1.0e-6, (1.0 - prepared.cosineSlope * prepared.cosineSlope) +
                                                                     strataVerticalGradient * strataVerticalGradient));
        layers.rockUpwardNormalEstimate = std::clamp(strataVerticalGradient / gradientLength, -1.0, 1.0);
        const double snowReposeWeight = simulation::math::evaluateSmoothStep(volumetricSnowSheddingLowerUpwardNormal,
                                                                             volumetricSnowSheddingUpperUpwardNormal,
                                                                             layers.rockUpwardNormalEstimate);
        const double snowAttachment =
            1.0 - simulation::math::evaluateSmoothStep(0.10, 1.05, std::max(0.0, signedDistance));
        layers.snowLayerThicknessMeters = prepared.snowThicknessScaleMeters * snowReposeWeight * snowAttachment;
        if (layers.snowLayerThicknessMeters > 0.005) {
            const double snowTopElevationMeters =
                prepared.solidBedElevationMeters + prepared.glacierThicknessMeters + layers.snowLayerThicknessMeters;
            layers.depthBelowSnowTopMeters = std::max(0.0, snowTopElevationMeters - pointChartMeters.y);
            signedDistance -= layers.snowLayerThicknessMeters * std::max(0.35, layers.rockUpwardNormalEstimate);
        }
    } else {
        layers.rockUpwardNormalEstimate = prepared.cosineSlope;
    }

    layers.signedDistanceMeters = signedDistance;
    return layers;
}

[[nodiscard]] inline VolumetricTerrainLayerBreakdown evaluateVolumetricTerrainLayers(
    const VolumetricTerrainColumnContext& column, glm::dvec3 pointChartMeters) noexcept {
    const PreparedVolumetricColumn prepared = prepareVolumetricColumn(column, {pointChartMeters.x, pointChartMeters.z});
    return evaluatePreparedVolumetricLayers(prepared, pointChartMeters);
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
