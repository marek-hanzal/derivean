#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricTerrainNoise.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Compact column-hoisted 3D sculpting state precomputed once per planet-fixed column to eliminate per-Y trig,
// smoothstep, 3D Voronoi clay-crack, and fracture-warp recomputation during 18^3 Dual Contouring brick sampling.
struct PreparedVolumetricColumn {
    glm::dvec3 planetFixedSurfaceMeters{0.0, 0.0, 0.0};
    glm::dvec3 surfaceDirectionUnit{0.0, 1.0, 0.0};
    double solidBedElevationMeters = 0.0;
    double macroGradientEast = 0.0;
    double macroGradientSouth = 0.0;
    double cosineSlope = 1.0;
    double sineSlope = 0.0;
    double beddingDipOffsetMeters = 0.0;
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

[[nodiscard]] inline PreparedVolumetricColumn prepareVolumetricColumn(
    const VolumetricTerrainColumnContext& column) noexcept {
    PreparedVolumetricColumn prepared{};
    prepared.planetFixedSurfaceMeters = column.planetFixedSurfaceMeters;
    prepared.surfaceDirectionUnit = column.surfaceDirectionUnit;
    prepared.solidBedElevationMeters = column.solidBedElevationMeters;
    prepared.macroGradientEast = column.macroGradientEast;
    prepared.macroGradientSouth = column.macroGradientSouth;
    prepared.sculptingWeight =
        std::clamp(column.sculptingLevelOfDetailWeight * column.moltenSuppressionWeight, 0.0, 1.0);
    const double horizontalSlope = std::hypot(column.macroGradientEast, column.macroGradientSouth);
    prepared.cosineSlope = 1.0 / std::sqrt(1.0 + horizontalSlope * horizontalSlope);
    prepared.sineSlope = horizontalSlope * prepared.cosineSlope;
    prepared.planetSeed = column.planetSeed != 0U ? column.planetSeed : volumetricDefaultPlanetSeed;

    // Keep material soil thickness independent of LOD sculpting weight so soil/vegetation shading stays seamless
    // across the 32 m -> 64 m LOD boundary and 512 m heightfield handoff.
    const double soilSlopeRetention =
        1.0 - simulation::math::evaluateSmoothStep(volumetricSoilSheddingLowerSlope, volumetricSoilSheddingUpperSlope,
                                                   horizontalSlope);
    prepared.effectiveSoilThicknessMeters = column.soilThicknessMeters * soilSlopeRetention;
    if (prepared.sculptingWeight <= 1.0e-6) {
        return prepared;
    }

    prepared.beddingDipOffsetMeters = column.beddingDipOffsetMeters;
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
            3.1 * evaluateScaledVolumetricGradientNoise(column.planetFixedSurfaceMeters, 14.0,
                                                        prepared.planetSeed ^ 0x3C6EF372FE94F82BULL) +
            0.9 * evaluateScaledVolumetricGradientNoise(column.planetFixedSurfaceMeters + glm::dvec3{7.3, -2.9, -5.1},
                                                        4.8, prepared.planetSeed ^ 0x5BE0CD19137E2179ULL);
    }

    const double talusSlopeWindow =
        simulation::math::evaluateSmoothStep(0.36, volumetricTalusReposeLowerGradient, horizontalSlope) *
        (1.0 - simulation::math::evaluateSmoothStep(volumetricTalusReposeUpperGradient, 1.18, horizontalSlope));
    prepared.talusWeight = std::clamp(static_cast<double>(column.layerStack.talusScreeCoverFraction) *
                                          (0.35 + 0.65 * talusSlopeWindow) * prepared.sculptingWeight,
                                      0.0, 1.0);

    // Plant root mats bind cohesive soil against desiccation cracking; fissures emerge only on real cohesive bare clay.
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
            const glm::dvec3 surfaceMeters = column.planetFixedSurfaceMeters;
            glm::dvec3 warpOffsetMeters =
                evaluatePlanetFixedWarpVectorThreeDimensionalMeters(surfaceMeters, 7.2, 1.15, prepared.planetSeed) +
                evaluatePlanetFixedWarpVectorThreeDimensionalMeters(surfaceMeters, 2.8, 0.35,
                                                                    prepared.planetSeed ^ 0x9B05688C2B3E6C1FULL);
            warpOffsetMeters -= glm::dot(warpOffsetMeters, column.surfaceDirectionUnit) * column.surfaceDirectionUnit;
            const double edgeDistanceMeters = evaluateVoronoiCrackEdgeDistanceThreeDimensionalMeters(
                surfaceMeters + warpOffsetMeters, volumetricClayCrackCellWavelengthMeters,
                prepared.planetSeed ^ 0x61C8864680B583EBULL);
            const double crackHalfWidth = volumetricClayCrackHalfWidthMeters * (0.50 + 0.18 * crackIntensity);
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
            const glm::dvec3 surfaceMeters = column.planetFixedSurfaceMeters;
            const glm::dvec3 crevasseWarpMeters = evaluatePlanetFixedWarpVectorThreeDimensionalMeters(
                surfaceMeters, 11.0, 1.35, prepared.planetSeed ^ 0xA54FF53A5F1D36F1ULL);
            const double crevasseEdgeMeters = evaluateVoronoiCrackEdgeDistanceThreeDimensionalMeters(
                surfaceMeters + crevasseWarpMeters, 9.0, prepared.planetSeed ^ 0xA54FF53A5F1D36F1ULL);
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
    output.planetFixedSurfaceMeters =
        first.planetFixedSurfaceMeters + fraction * (second.planetFixedSurfaceMeters - first.planetFixedSurfaceMeters);
    const glm::dvec3 blendedDirection =
        first.surfaceDirectionUnit + fraction * (second.surfaceDirectionUnit - first.surfaceDirectionUnit);
    const double directionLength = glm::length(blendedDirection);
    if (directionLength > 1.0e-12) {
        output.surfaceDirectionUnit = blendedDirection / directionLength;
    }
    output.solidBedElevationMeters = mixScalar(first.solidBedElevationMeters, second.solidBedElevationMeters);
    output.macroGradientEast = mixScalar(first.macroGradientEast, second.macroGradientEast);
    output.macroGradientSouth = mixScalar(first.macroGradientSouth, second.macroGradientSouth);
    output.cosineSlope = mixScalar(first.cosineSlope, second.cosineSlope);
    output.sineSlope = mixScalar(first.sineSlope, second.sineSlope);
    output.beddingDipOffsetMeters = mixScalar(first.beddingDipOffsetMeters, second.beddingDipOffsetMeters);
    output.tectonicFoldWarpMeters = mixScalar(first.tectonicFoldWarpMeters, second.tectonicFoldWarpMeters);
    output.strataStrength = mixScalar(first.strataStrength, second.strataStrength);
    output.fractureActivity = mixScalar(first.fractureActivity, second.fractureActivity);
    output.fractureHorizontalWarpMeters =
        mixScalar(first.fractureHorizontalWarpMeters, second.fractureHorizontalWarpMeters);
    output.talusWeight = mixScalar(first.talusWeight, second.talusWeight);
    output.effectiveSoilThicknessMeters =
        mixScalar(first.effectiveSoilThicknessMeters, second.effectiveSoilThicknessMeters);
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
