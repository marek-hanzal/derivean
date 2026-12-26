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
        const double rawWave = static_cast<double>(entry.rawWave) + compositionBias;
        return EvaluatedStrataResponse{
            .combinedWave = std::clamp(0.55 * rawWave + 0.45 * static_cast<double>(entry.shelfWave), -1.25, 1.25),
            .laminaWave = static_cast<double>(entry.laminaWave),
            .combinedDerivative = static_cast<double>(entry.combinedDerivative),
        };
    }

    double majorValue = 0.0;
    double mediumValue = 0.0;
    double laminaValue = 0.0;
    double majorDerivative = 0.0;
    double mediumDerivative = 0.0;
    double laminaDerivative = 0.0;
    if (needsDerivative) {
        const StratigraphicWaveSample majorWave =
            evaluateStratigraphicWaveWithDerivative(stratigraphicCoordinate, 9.5, planetSeed ^ 0x4A19C3E7B5D20111ULL);
        const StratigraphicWaveSample mediumWave =
            evaluateStratigraphicWaveWithDerivative(stratigraphicCoordinate, 3.2, planetSeed ^ 0x8F2B6D14E39A0222ULL);
        const StratigraphicWaveSample laminaWave =
            evaluateStratigraphicWaveWithDerivative(stratigraphicCoordinate, 1.05, planetSeed ^ 0xC5E17A89043F0333ULL);
        majorValue = majorWave.value;
        mediumValue = mediumWave.value;
        laminaValue = laminaWave.value;
        majorDerivative = majorWave.derivativePerMeter;
        mediumDerivative = mediumWave.derivativePerMeter;
        laminaDerivative = laminaWave.derivativePerMeter;
    } else {
        majorValue =
            evaluateStratigraphicWaveValue(stratigraphicCoordinate, 1.0 / 9.5, planetSeed ^ 0x4A19C3E7B5D20111ULL);
        mediumValue =
            evaluateStratigraphicWaveValue(stratigraphicCoordinate, 1.0 / 3.2, planetSeed ^ 0x8F2B6D14E39A0222ULL);
        laminaValue =
            evaluateStratigraphicWaveValue(stratigraphicCoordinate, 1.0 / 1.05, planetSeed ^ 0xC5E17A89043F0333ULL);
    }

    const double rawWave = 0.48 * majorValue + 0.36 * mediumValue + 0.16 * laminaValue + compositionBias;
    constexpr double shelfFrequency = (2.0 * std::numbers::pi) / 3.4;
    const double warpedPhase = stratigraphicCoordinate * shelfFrequency + 1.35 * majorValue;
    const double sinePhase = fastVolumetricSineRadians(warpedPhase);
    const double cosinePhase = fastVolumetricCosineRadians(warpedPhase);
    constexpr double cosineHalf = 0.8775825618903728;
    constexpr double sineHalf = 0.4794255386042030;
    const double sineDouble = 2.0 * sinePhase * cosinePhase;
    const double cosineDouble = cosinePhase * cosinePhase - sinePhase * sinePhase;
    const double shelfWave = sinePhase + 0.28 * (sineDouble * cosineHalf - cosineDouble * sineHalf);

    double combinedDerivative = 0.0;
    if (needsDerivative) {
        const double rawDerivative = 0.48 * majorDerivative + 0.36 * mediumDerivative + 0.16 * laminaDerivative;
        const double shelfDerivative = (cosinePhase + 0.56 * (cosineDouble * cosineHalf + sineDouble * sineHalf)) *
                                       (shelfFrequency + 1.35 * majorDerivative);
        combinedDerivative = 0.55 * rawDerivative + 0.45 * shelfDerivative;
    }
    return EvaluatedStrataResponse{
        .combinedWave = std::clamp(0.55 * rawWave + 0.45 * shelfWave, -1.25, 1.25),
        .laminaWave = laminaValue,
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

    double signedDistance = elevationOffsetMeters * prepared.cosineSlope;
    double lateralSlopePerMeter = 0.0;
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

        const double lateralScale = strata.combinedWave >= 0.0 ? volumetricMaximumCaprockProtrusionMeters
                                                               : volumetricMaximumShaleRecessionMeters;
        const double lateralDisplacementMeters =
            std::clamp(prepared.strataStrength * lateralScale * (strata.combinedWave / 1.25),
                       -volumetricMaximumShaleRecessionMeters, volumetricMaximumCaprockProtrusionMeters);
        signedDistance -= lateralDisplacementMeters * prepared.sineSlope;
        if (needsSlopeDerivative && prepared.strataStrength > 1.0e-5) {
            lateralSlopePerMeter = prepared.strataStrength * (lateralScale / 1.25) * strata.combinedDerivative;
        }
    }

    if (prepared.fractureActivity > 1.0e-3) {
        const double jointWarp =
            prepared.fractureHorizontalWarpMeters + 0.22 * fastVolumetricSineRadians(0.38 * pointChartMeters.y);
        constexpr double conjugateCosine = 0.4694715627858908;
        constexpr double conjugateSine = 0.8829475928589270;
        const double conjugateCoordinate =
            alongStrikeMeters * conjugateCosine + crossStrikeMeters * conjugateSine + 0.45 * pointChartMeters.y;
        const double primaryPhase =
            std::abs(fastVolumetricSineRadians((crossStrikeMeters + jointWarp) * (std::numbers::pi / 4.8)));
        const double conjugatePhase =
            std::abs(fastVolumetricSineRadians((conjugateCoordinate - 0.75 * jointWarp) * (std::numbers::pi / 6.2)));
        const double cleftFactor =
            std::max(1.0 - simulation::math::evaluateSmoothStep(0.0, 0.22, primaryPhase),
                     0.85 * (1.0 - simulation::math::evaluateSmoothStep(0.0, 0.20, conjugatePhase)));
        layers.fractureCarveWeight = cleftFactor * prepared.fractureActivity;
        signedDistance += layers.fractureCarveWeight * volumetricMaximumFractureCarveDepthMeters;
    }

    layers.talusWeight = prepared.talusWeight;
    if (prepared.talusWeight > 1.0e-3) {
        const double clastRelief =
            evaluateAngularTalusRubbleField(pointChartMeters, prepared.planetSeed ^ 0xBB67AE8584CAA73BULL);
        signedDistance -= prepared.talusWeight * (0.08 + volumetricMaximumTalusReliefMeters * clastRelief);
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
        const double verticalGradient = prepared.cosineSlope - lateralSlopePerMeter * prepared.sineSlope;
        const double gradientLength = std::sqrt(std::max(1.0e-6, (1.0 - prepared.cosineSlope * prepared.cosineSlope) +
                                                                     verticalGradient * verticalGradient));
        layers.rockUpwardNormalEstimate = std::clamp(verticalGradient / gradientLength, -1.0, 1.0);
        const double snowReposeWeight = simulation::math::evaluateSmoothStep(volumetricSnowSheddingLowerUpwardNormal,
                                                                             volumetricSnowSheddingUpperUpwardNormal,
                                                                             layers.rockUpwardNormalEstimate);
        layers.snowLayerThicknessMeters = prepared.snowThicknessScaleMeters * snowReposeWeight;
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
