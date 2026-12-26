#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Compact column-hoisted 3D sculpting state precomputed once per (east, south) column to eliminate per-Y trig,
// smoothstep, Voronoi clay-crack, and fracture-warp recomputation during 18^3 Dual Contouring brick sampling.
struct PreparedVolumetricColumn {
    double solidBedElevationMeters = 0.0;
    double macroGradientEast = 0.0;
    double macroGradientSouth = 0.0;
    double cosineSlope = 1.0;
    double sineSlope = 0.0;
    double strikeEast = 1.0;
    double strikeSouth = 0.0;
    double tangentBeddingDip = 0.0;
    double tectonicFoldWarpMeters = 0.0;
    double compositionBias = 0.0;
    double strataStrength = 0.0;
    double cliffWeight = 0.0;
    double fractureActivity = 0.0;
    double fractureHorizontalWarpMeters = 0.0;
    double talusWeight = 0.0;
    double effectiveSoilThicknessMeters = 0.0;
    double clayCrackCarveDepthMeters = 0.0;
    double clayCrackCarveFraction = 0.0;
    double glacierThicknessMeters = 0.0;
    double glacierEffectiveThicknessMeters = 0.0;
    double glacierCrevasseFraction = 0.0;
    double snowThicknessScaleMeters = 0.0;
    double activeUndercutExtentMeters = 0.5;
    double activeOverhangExtentMeters = 0.5;
    double sculptingWeight = 1.0;
    std::uint64_t planetSeed = volumetricDefaultPlanetSeed;
};

[[nodiscard]] inline PreparedVolumetricColumn prepareVolumetricColumn(const VolumetricTerrainColumnContext& column,
                                                                      glm::dvec2 chartPositionMeters) noexcept {
    PreparedVolumetricColumn prepared{};
    prepared.solidBedElevationMeters = column.solidBedElevationMeters;
    prepared.macroGradientEast = column.macroGradientEast;
    prepared.macroGradientSouth = column.macroGradientSouth;
    prepared.sculptingWeight = std::clamp(column.horizonTaperWeight * column.moltenSuppressionWeight, 0.0, 1.0);
    const double horizontalSlope = std::hypot(column.macroGradientEast, column.macroGradientSouth);
    prepared.cosineSlope = 1.0 / std::sqrt(1.0 + horizontalSlope * horizontalSlope);
    prepared.sineSlope = horizontalSlope * prepared.cosineSlope;
    prepared.planetSeed = column.planetSeed != 0U ? column.planetSeed : volumetricDefaultPlanetSeed;
    if (prepared.sculptingWeight <= 1.0e-6) {
        return prepared;
    }

    prepared.strikeEast = column.strikeEast;
    prepared.strikeSouth = column.strikeSouth;
    prepared.tangentBeddingDip = std::tan(column.beddingDipRadians);
    prepared.tectonicFoldWarpMeters = column.tectonicFoldWarpMeters;
    prepared.compositionBias =
        0.18 * (column.stratigraphyContext.sandstoneShare + 0.85 * column.stratigraphyContext.carbonateShare -
                column.stratigraphyContext.shaleShare);

    const double effectiveSlope = std::max(horizontalSlope, column.macroSlopeMagnitude);
    const double cliffWeight = simulation::math::evaluateSmoothStep(
        volumetricBedrockOverhangLowerSlope, volumetricBedrockOverhangUpperSlope, effectiveSlope);
    const double exposedBedrockShare = 1.0 - simulation::math::evaluateSmoothStep(
                                                 0.18, 0.65, static_cast<double>(column.layerStack.soilCoverFraction));
    const double moderateOutcropWeight =
        simulation::math::evaluateSmoothStep(volumetricBedrockOutcropLowerSlope, volumetricBedrockOutcropUpperSlope,
                                             effectiveSlope) *
        exposedBedrockShare * (1.0 - cliffWeight);
    // Sedimentary provinces form bold differential caprock ledges; crystalline granite/basalt peaks favor angular
    // diagonal jointing and fractured crags with virtually zero horizontal bedding shelves.
    const double sedimentaryDominance =
        0.04 + 0.96 * simulation::math::evaluateSmoothStep(0.18, 0.55,
                                                           column.stratigraphyContext.sedimentaryStratigraphyWeight);
    prepared.cliffWeight = cliffWeight;
    prepared.strataStrength =
        (cliffWeight + 0.14 * moderateOutcropWeight) * prepared.sculptingWeight * sedimentaryDominance *
        (0.45 + 0.55 * std::max(column.stratigraphyContext.sedimentaryStratigraphyWeight, column.rockResistanceScale));

    const double crystallineFractureBoost =
        1.0 + 0.70 * (1.0 - std::clamp(column.stratigraphyContext.sedimentaryStratigraphyWeight, 0.0, 1.0));
    prepared.fractureActivity = std::clamp((cliffWeight + 0.10 * moderateOutcropWeight) * prepared.sculptingWeight *
                                               crystallineFractureBoost * (0.32 + 0.68 * column.brittleDamage) *
                                               (1.0 - 0.65 * static_cast<double>(column.layerStack.soilCoverFraction)),
                                           0.0, 1.35);
    if (prepared.fractureActivity > 1.0e-3) {
        prepared.fractureHorizontalWarpMeters =
            3.1 * evaluateScaledVolumetricGradientNoise({chartPositionMeters.x, 0.0, chartPositionMeters.y}, 14.0,
                                                        prepared.planetSeed ^ 0x3C6EF372FE94F82BULL) +
            0.9 * evaluateScaledVolumetricGradientNoise({chartPositionMeters.x + 7.3, 0.0, chartPositionMeters.y - 5.1},
                                                        4.8, prepared.planetSeed ^ 0x5BE0CD19137E2179ULL);
    }

    const double talusSlopeWindow =
        simulation::math::evaluateSmoothStep(0.36, volumetricTalusReposeLowerGradient, horizontalSlope) *
        (1.0 - simulation::math::evaluateSmoothStep(volumetricTalusReposeUpperGradient, 1.18, horizontalSlope));
    prepared.talusWeight = std::clamp(static_cast<double>(column.layerStack.talusScreeCoverFraction) *
                                          (0.35 + 0.65 * talusSlopeWindow) * prepared.sculptingWeight,
                                      0.0, 1.0);

    const double soilSlopeRetention =
        1.0 - simulation::math::evaluateSmoothStep(volumetricSoilSheddingLowerSlope, volumetricSoilSheddingUpperSlope,
                                                   horizontalSlope);
    // Keep material soil thickness independent of radial horizon taper so soil/vegetation cover never strips to bare
    // rock in the 460-512 m ring; only geometric crack/strata/snow displacement tapers to 0.0 at 512 m.
    prepared.effectiveSoilThicknessMeters = column.soilThicknessMeters * soilSlopeRetention;

    // Plant root mats bind cohesive soil against desiccation cracking; fissures emerge only on real cohesive bare clay
    // soil (never on bare bedrock, glacial rock flour, deflation lag, or loose aeolian sand).
    const bool cohesiveClayRegimeAllowed =
        column.layerStack.soilRegime != surfaceExplorer::surfaceSoilRegimeGlacialRockFlour &&
        column.layerStack.soilRegime != surfaceExplorer::surfaceSoilRegimeAeolianBeachSand &&
        column.layerStack.soilRegime != surfaceExplorer::surfaceSoilRegimeIronDeflationRegolith;
    const double bareSoilExposure =
        1.0 - simulation::math::evaluateSmoothStep(0.12, 0.42,
                                                   static_cast<double>(column.layerStack.vegetationCoverFraction));
    const double cohesiveClayGate =
        (cohesiveClayRegimeAllowed ? 1.0 : 0.0) * prepared.sculptingWeight * bareSoilExposure *
        simulation::math::evaluateSmoothStep(0.22, 0.55, prepared.effectiveSoilThicknessMeters) *
        (1.0 - simulation::math::evaluateSmoothStep(
                   0.45, 0.85, static_cast<double>(column.processPoint.sandAccumulationPotential))) *
        (1.0 -
         simulation::math::evaluateSmoothStep(0.55, 0.85, static_cast<double>(column.layerStack.snowBlanketFraction))) *
        (1.0 - simulation::math::evaluateSmoothStep(0.35, volumetricClayCohesionCrackSlopeCeiling, horizontalSlope));
    if (cohesiveClayGate > 1.0e-3) {
        const double desiccationDrive = simulation::math::evaluateSmoothStep(
            0.85, volumetricClayCohesionCrackAridityUpper, static_cast<double>(column.processPoint.budykoAridityIndex));
        const double runoffDrive =
            simulation::math::evaluateSmoothStep(
                0.80, 12.0, static_cast<double>(column.processPoint.runoffDischargeCubicMetersPerSecond)) *
            simulation::math::evaluateSmoothStep(0.05, 0.22, horizontalSlope);
        const double crackIntensity = cohesiveClayGate * std::clamp(std::max(desiccationDrive, runoffDrive), 0.0, 1.0);
        if (crackIntensity > 1.0e-3) {
            const glm::dvec2 warpOffset{
                1.55 * evaluateScaledVolumetricGradientNoise({chartPositionMeters.x, 0.0, chartPositionMeters.y}, 6.5,
                                                             prepared.planetSeed ^ 0x6A09E667F3BCC908ULL) +
                    0.55 * evaluateScaledVolumetricGradientNoise({chartPositionMeters.x, 0.0, chartPositionMeters.y},
                                                                 2.4, prepared.planetSeed ^ 0x9B05688C2B3E6C1FULL),
                1.55 * evaluateScaledVolumetricGradientNoise(
                           {chartPositionMeters.x + 19.3, 0.0, chartPositionMeters.y - 11.7}, 6.5,
                           prepared.planetSeed ^ 0x3C6EF372FE94F82AULL) +
                    0.55 * evaluateScaledVolumetricGradientNoise(
                               {chartPositionMeters.x - 7.1, 0.0, chartPositionMeters.y + 13.4}, 2.4,
                               prepared.planetSeed ^ 0x1F83D9ABFB41BD6BULL),
            };
            const double edgeDistanceMeters = evaluateVoronoiCrackEdgeDistanceMeters(
                chartPositionMeters + warpOffset, volumetricClayCrackCellWavelengthMeters,
                prepared.planetSeed ^ 0x61C8864680B583EBULL);
            const double crackHalfWidth = volumetricClayCrackHalfWidthMeters * (0.82 + 0.28 * crackIntensity);
            if (edgeDistanceMeters < crackHalfWidth) {
                const double normalizedTrench =
                    1.0 - simulation::math::evaluateSmoothStep(0.0, crackHalfWidth, edgeDistanceMeters);
                const double trenchProfile = std::pow(normalizedTrench, 0.85);
                prepared.clayCrackCarveFraction = trenchProfile * crackIntensity;
                prepared.clayCrackCarveDepthMeters =
                    std::min(prepared.effectiveSoilThicknessMeters * 0.95, 1.05) * prepared.clayCrackCarveFraction;
            }
        }
    }

    const double glacierSlopeRetention =
        1.0 - simulation::math::evaluateSmoothStep(volumetricGlacierSheddingLowerSlope,
                                                   volumetricGlacierSheddingUpperSlope, horizontalSlope);
    prepared.glacierThicknessMeters =
        column.glacialBlueIceThicknessMeters * glacierSlopeRetention * prepared.sculptingWeight;
    prepared.glacierEffectiveThicknessMeters = prepared.glacierThicknessMeters;
    if (prepared.glacierThicknessMeters > 0.02) {
        const double crevasseSlopeGate = simulation::math::evaluateSmoothStep(0.08, 0.35, horizontalSlope);
        if (crevasseSlopeGate > 1.0e-3) {
            const double crossStrike =
                chartPositionMeters.x * (-prepared.strikeSouth) + chartPositionMeters.y * prepared.strikeEast;
            const double alongStrike =
                chartPositionMeters.x * prepared.strikeEast + chartPositionMeters.y * prepared.strikeSouth;
            const double crevasseEdgeMeters = evaluateVoronoiCrackEdgeDistanceMeters(
                {alongStrike * 0.75, crossStrike * 1.25}, 9.0, prepared.planetSeed ^ 0xA54FF53A5F1D36F1ULL);
            if (crevasseEdgeMeters < 0.72) {
                const double crevasseProfile =
                    1.0 - simulation::math::evaluateSmoothStep(0.0, 0.72, crevasseEdgeMeters);
                prepared.glacierCrevasseFraction = crevasseProfile * crevasseSlopeGate;
                prepared.glacierEffectiveThicknessMeters *= (1.0 - 0.65 * prepared.glacierCrevasseFraction);
            }
        }
    }

    prepared.snowThicknessScaleMeters = column.snowBlanketThicknessMeters * prepared.sculptingWeight;
    const double inverseCosineSlope = 1.0 / std::max(prepared.cosineSlope, 0.25);
    const double lateralVerticalScale = prepared.sineSlope * inverseCosineSlope;
    prepared.activeUndercutExtentMeters =
        0.35 + std::max(prepared.strataStrength * volumetricMaximumShaleRecessionMeters * lateralVerticalScale +
                            prepared.fractureActivity * volumetricMaximumFractureCarveDepthMeters * inverseCosineSlope,
                        prepared.clayCrackCarveDepthMeters);
    prepared.activeOverhangExtentMeters =
        0.35 + prepared.strataStrength * volumetricMaximumCaprockProtrusionMeters * lateralVerticalScale +
        prepared.talusWeight * (0.08 + volumetricMaximumTalusReliefMeters) * inverseCosineSlope +
        prepared.glacierThicknessMeters + prepared.snowThicknessScaleMeters;
    return prepared;
}

[[nodiscard]] inline PreparedVolumetricColumn mixPreparedVolumetricColumns(const PreparedVolumetricColumn& first,
                                                                           const PreparedVolumetricColumn& second,
                                                                           double fraction) noexcept {
    const auto mixScalar = [fraction](double lowerValue, double upperValue) noexcept {
        return lowerValue + fraction * (upperValue - lowerValue);
    };
    PreparedVolumetricColumn output = fraction < 0.5 ? first : second;
    output.solidBedElevationMeters = mixScalar(first.solidBedElevationMeters, second.solidBedElevationMeters);
    output.macroGradientEast = mixScalar(first.macroGradientEast, second.macroGradientEast);
    output.macroGradientSouth = mixScalar(first.macroGradientSouth, second.macroGradientSouth);
    output.cosineSlope = mixScalar(first.cosineSlope, second.cosineSlope);
    output.sineSlope = mixScalar(first.sineSlope, second.sineSlope);
    output.tectonicFoldWarpMeters = mixScalar(first.tectonicFoldWarpMeters, second.tectonicFoldWarpMeters);
    output.strataStrength = mixScalar(first.strataStrength, second.strataStrength);
    output.fractureActivity = mixScalar(first.fractureActivity, second.fractureActivity);
    output.fractureHorizontalWarpMeters =
        mixScalar(first.fractureHorizontalWarpMeters, second.fractureHorizontalWarpMeters);
    output.talusWeight = mixScalar(first.talusWeight, second.talusWeight);
    output.clayCrackCarveDepthMeters = mixScalar(first.clayCrackCarveDepthMeters, second.clayCrackCarveDepthMeters);
    output.clayCrackCarveFraction = mixScalar(first.clayCrackCarveFraction, second.clayCrackCarveFraction);
    output.glacierEffectiveThicknessMeters =
        mixScalar(first.glacierEffectiveThicknessMeters, second.glacierEffectiveThicknessMeters);
    output.glacierCrevasseFraction = mixScalar(first.glacierCrevasseFraction, second.glacierCrevasseFraction);
    output.snowThicknessScaleMeters = mixScalar(first.snowThicknessScaleMeters, second.snowThicknessScaleMeters);
    output.sculptingWeight = mixScalar(first.sculptingWeight, second.sculptingWeight);
    return output;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
