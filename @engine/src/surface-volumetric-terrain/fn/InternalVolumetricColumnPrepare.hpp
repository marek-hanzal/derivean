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

    const double cliffWeight = simulation::math::evaluateSmoothStep(
        volumetricBedrockOverhangLowerSlope, volumetricBedrockOverhangUpperSlope, column.macroSlopeMagnitude);
    prepared.cliffWeight = cliffWeight;
    prepared.strataStrength =
        cliffWeight * prepared.sculptingWeight *
        (0.42 + 0.58 * std::max(column.stratigraphyContext.sedimentaryStratigraphyWeight, column.rockResistanceScale));

    prepared.fractureActivity = cliffWeight * prepared.sculptingWeight * (0.25 + 0.75 * column.brittleDamage) *
                                (1.0 - 0.65 * static_cast<double>(column.layerStack.soilCoverFraction));
    if (prepared.fractureActivity > 1.0e-3) {
        prepared.fractureHorizontalWarpMeters =
            1.6 * evaluateScaledVolumetricGradientNoise({chartPositionMeters.x, 0.0, chartPositionMeters.y}, 11.0,
                                                        prepared.planetSeed ^ 0x3C6EF372FE94F82BULL);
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
    prepared.effectiveSoilThicknessMeters = column.soilThicknessMeters * soilSlopeRetention * prepared.sculptingWeight;

    const double cohesiveClayGate =
        simulation::math::evaluateSmoothStep(0.15, 0.45, prepared.effectiveSoilThicknessMeters) *
        (1.0 - simulation::math::evaluateSmoothStep(
                   0.45, 0.85, static_cast<double>(column.processPoint.sandAccumulationPotential))) *
        (1.0 -
         simulation::math::evaluateSmoothStep(0.55, 0.85, static_cast<double>(column.layerStack.snowBlanketFraction))) *
        (1.0 - simulation::math::evaluateSmoothStep(0.35, volumetricClayCohesionCrackSlopeCeiling, horizontalSlope));
    if (cohesiveClayGate > 1.0e-3) {
        const double desiccationDrive = simulation::math::evaluateSmoothStep(
            volumetricClayCohesionCrackAridityLower, volumetricClayCohesionCrackAridityUpper,
            static_cast<double>(column.processPoint.budykoAridityIndex));
        const double runoffDrive =
            simulation::math::evaluateSmoothStep(
                0.25, 10.0, static_cast<double>(column.processPoint.runoffDischargeCubicMetersPerSecond)) *
            simulation::math::evaluateSmoothStep(0.02, 0.18, horizontalSlope);
        const double curvatureDrive = simulation::math::evaluateSmoothStep(
            1.0e-5, 1.5e-4, static_cast<double>(column.processPoint.topographicLaplacianPerMeter));
        const double crackIntensity =
            cohesiveClayGate * std::clamp(std::max({desiccationDrive, runoffDrive, curvatureDrive}), 0.0, 1.0);
        if (crackIntensity > 1.0e-3) {
            const glm::dvec2 warpOffset{
                1.25 * evaluateScaledVolumetricGradientNoise({chartPositionMeters.x, 0.0, chartPositionMeters.y}, 12.0,
                                                             prepared.planetSeed ^ 0x6A09E667F3BCC908ULL),
                1.25 * evaluateScaledVolumetricGradientNoise(
                           {chartPositionMeters.x + 19.3, 0.0, chartPositionMeters.y - 11.7}, 12.0,
                           prepared.planetSeed ^ 0x3C6EF372FE94F82AULL),
            };
            const double edgeDistanceMeters = evaluateVoronoiCrackEdgeDistanceMeters(
                chartPositionMeters + warpOffset, volumetricClayCrackCellWavelengthMeters,
                prepared.planetSeed ^ 0x61C8864680B583EBULL);
            const double crackHalfWidth = volumetricClayCrackHalfWidthMeters * (0.80 + 0.30 * crackIntensity);
            if (edgeDistanceMeters < crackHalfWidth) {
                const double normalizedTrench =
                    1.0 - simulation::math::evaluateSmoothStep(0.0, crackHalfWidth, edgeDistanceMeters);
                const double trenchProfile = std::pow(normalizedTrench, 0.85);
                prepared.clayCrackCarveFraction = trenchProfile * crackIntensity;
                prepared.clayCrackCarveDepthMeters =
                    std::min(prepared.effectiveSoilThicknessMeters * 1.15, 1.55) * prepared.clayCrackCarveFraction;
            }
        }
    }

    prepared.glacierThicknessMeters = column.glacialBlueIceThicknessMeters * prepared.sculptingWeight;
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
