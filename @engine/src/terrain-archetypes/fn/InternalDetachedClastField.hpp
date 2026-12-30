#pragma once

#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalDetachedClastCluster.hpp"
#include "terrain-archetypes/fn/InternalDetachedClastProfiles.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterVolumeStackBridge.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/ArchetypeVolumeSample.hpp"
#include "terrain-archetypes/schema/RegionalArchetypeWeights.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline double evaluateClastVisibilityWeight(const ArchetypeLodContext& lodContext) noexcept {
    return evaluateMicroClutterVisibilityWeight(lodContext);
}

// Pure physical detached-clast field evaluator driven by Pass 4 fractureProximity, Pass 5 talus mantle, slope repose
// (Selby 1993), Lekner & Dorf (1988) wet darkening, and Kokaly et al. (2017) USGS optics (docs/credits.md).
[[nodiscard]] inline DetachedClastCandidateProfile evaluateDetachedClastProfile(
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    const ArchetypeVolumeSample& volumeSample, const core::Vector3Double& terrainNormalUnit,
    const core::Vector3Double& radialUpUnit, const MicroClutterGeologicalDrive& geologicalDrive,
    std::uint64_t variantHashBits) noexcept {
    using namespace surfaceExplorer;

    if (regionalWeights.isFallback || volumeSample.isFallbackGrey) {
        return {};
    }
    const double moltenWeight = static_cast<double>(
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)]);
    const double waterWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)]);
    const double fallbackWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)]);
    if (moltenWeight > 0.05 || waterWeight > 0.05) {
        return evaluateMoltenOrOceanClastProfile(worldContext, volumeSample, moltenWeight, waterWeight,
                                                 variantHashBits);
    }

    const double landWeight = std::clamp(1.0 - moltenWeight - waterWeight - fallbackWeight, 0.0, 1.0);
    if (landWeight <= 0.05) {
        return {};
    }
    const double localTemperatureKelvin =
        sanitizeFiniteDouble(static_cast<double>(volumeSample.temperatureKelvin), defaultSurfaceTemperatureKelvin);
    const double wetnessFraction = sanitizeClampedUnitDouble(static_cast<double>(volumeSample.wetnessFraction));
    const double snowIceCover =
        std::max(sanitizeClampedUnitDouble(static_cast<double>(volumeSample.snowIceCoverFraction)),
                 geologicalDrive.snowIceMantleWeight);
    const double surfaceRoughness = std::clamp(static_cast<double>(volumeSample.roughness), 0.05, 1.0);
    const double upwardCosine = std::clamp(core::computeDotProduct(terrainNormalUnit, radialUpUnit), -1.0, 1.0);
    const double slopeGradient =
        computeTerrainSlopeGradient(terrainNormalUnit, radialUpUnit, worldContext.localSlopeGradient);

    const double talusMatter = std::max(evaluateMatterClassAffinity(volumeSample, surfaceMatterClassTalusScree),
                                        geologicalDrive.talusCoverWeight);
    const double carbonateMatter = evaluateMatterClassAffinity(volumeSample, surfaceMatterClassCarbonateLimestone);
    const double bedrockMatter =
        std::max({evaluateMatterClassAffinity(volumeSample, surfaceMatterClassIgneousGranite),
                  evaluateMatterClassAffinity(volumeSample, surfaceMatterClassSandstoneSedimentary),
                  evaluateMatterClassAffinity(volumeSample, surfaceMatterClassMaficCrystalline), carbonateMatter,
                  evaluateMatterClassAffinity(volumeSample, surfaceMatterClassShaleFine)});
    const bool isCryospherePrimary = volumeSample.primaryMatterClass == surfaceMatterClassSnowFirn ||
                                     volumeSample.primaryMatterClass == surfaceMatterClassGlacialBlueIce ||
                                     geologicalDrive.surficialDepositKind == surficialDepositKindSnowMantle ||
                                     geologicalDrive.surficialDepositKind == surficialDepositKindGlacialIce;

    // 1. Water-worn rounded river boulders & cobbles (5U) along active wet channels and cascade pool aprons.
    double riverBoulderDensity = 0.0;
    if (localTemperatureKelvin >= 273.15 && localTemperatureKelvin < 373.0 && snowIceCover < 0.25 &&
        !isCryospherePrimary) {
        const double gentleBankGate = evaluateHermiteSmoothStep(0.68, 0.90, upwardCosine);
        const double wetChannelSignal = evaluateHermiteSmoothStep(0.24, 0.62, wetnessFraction) *
                                        (1.0 - evaluateHermiteSmoothStep(0.46, 0.64, surfaceRoughness));
        const double wetCobbleBarSignal = talusMatter * evaluateHermiteSmoothStep(0.25, 0.60, wetnessFraction);
        const double liveFlowSignal = evaluateHermiteSmoothStep(
            0.05, 0.35, sanitizeNonNegativeDouble(worldContext.liveFlowVelocityMetersPerSecond));
        const double nonTurfGuard =
            (volumeSample.primaryMatterClass == surfaceMatterClassOrganicTurfMoss && wetnessFraction < 0.70) ? 0.0
                                                                                                             : 1.0;
        riverBoulderDensity = landWeight * gentleBankGate * nonTurfGuard *
                              std::max({wetChannelSignal, wetCobbleBarSignal, liveFlowSignal}) * 0.88;
    }

    // 2. Damp/dry karst carbonate rubble (3U) on exposed thick carbonate terrace shelves.
    double carbonateRubbleDensity = 0.0;
    if (!isCryospherePrimary && snowIceCover < 0.35 && carbonateMatter > 0.50 &&
        sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters) >= 12.0 && wetnessFraction >= 0.08 &&
        wetnessFraction < 0.55) {
        carbonateRubbleDensity = landWeight * carbonateMatter * evaluateHermiteSmoothStep(0.55, 0.82, upwardCosine) *
                                 (1.0 - evaluateHermiteSmoothStep(0.42, 0.55, wetnessFraction)) * 0.58;
    }

    // 3. Sharp angular talus/scree rock blocks (4U) concentrated by Pass 4 fractureProximity & Pass 5 talus aprons.
    double angularTalusDensity = 0.0;
    if (!isCryospherePrimary && snowIceCover < 0.55 && upwardCosine >= 0.36) {
        const double snowClearance = 1.0 - evaluateHermiteSmoothStep(0.20, 0.55, snowIceCover);
        const double reposeSeatability = evaluateHermiteSmoothStep(0.36, 0.62, upwardCosine);
        const double dryFactor = 1.0 - evaluateHermiteSmoothStep(0.40, 0.75, wetnessFraction);
        const double detailSlopeSignal =
            0.62 * evaluateHermiteSmoothStep(0.15, 1.20,
                                             static_cast<double>(volumeSample.threeDimensionalDetailAmplitudeMeters));
        const double steepRockSignal =
            bedrockMatter * std::max(evaluateHermiteSmoothStep(0.22, 0.65, slopeGradient), detailSlopeSignal) *
            dryFactor * 0.76;
        const double columnFractureDrive =
            std::max(sanitizeClampedUnitDouble(worldContext.brittleDamage), geologicalDrive.fractureProximity);
        const double brittleFractureSignal =
            evaluateHermiteSmoothStep(0.22, 0.68, columnFractureDrive) *
            (1.0 - evaluateHermiteSmoothStep(
                       0.08, 0.25, sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter))) *
            dryFactor * (0.45 + 0.42 * std::max(bedrockMatter, geologicalDrive.fractureProximity));
        const double fractureConcentrationBoost =
            0.78 + 0.34 * geologicalDrive.fractureProximity + 0.22 * geologicalDrive.talusCoverWeight;
        angularTalusDensity =
            landWeight * snowClearance * reposeSeatability *
            std::clamp(std::max({talusMatter * dryFactor * 0.94, steepRockSignal, brittleFractureSignal}) *
                           fractureConcentrationBoost,
                       0.0, 1.0);
    }

    if (riverBoulderDensity > 0.06 && riverBoulderDensity >= angularTalusDensity * 0.75) {
        // Compute wet river-cobble albedo from Lekner-Dorf darkened rock lithology rather than submerged turquoise
        // water bed tint so wet cobbles read as authentic dark wet stone or travertine limestone.
        const glm::vec3 dryLithologyRgb = evaluateDataDrivenLithologyAlbedoRgb(
            worldContext.basaltFraction, worldContext.felsicFraction, worldContext.carbonateFraction,
            worldContext.biogenicCarbonateFraction);
        const glm::vec3 riverCobbleBaseRgb =
            carbonateMatter > 0.45 ? glm::mix(dryLithologyRgb, glm::vec3{0.44f, 0.39f, 0.31f}, 0.55f)
                                   : glm::mix(dryLithologyRgb * 0.58f, glm::vec3{0.16f, 0.15f, 0.14f}, 0.50f);
        const glm::vec3 wetCobbleRgb =
            surfaceExplorer::evaluateLeknerDorfWetRockAlbedoRgb(riverCobbleBaseRgb, std::max(wetnessFraction, 0.72));
        return DetachedClastCandidateProfile{
            .categoryCode = microClutterCategoryRoundedRiverBoulder,
            .densityWeight = std::clamp(riverBoulderDensity, 0.0, 1.0),
            .minimumScaleMeters = roundedRiverBoulderMinimumScaleMeters,
            .maximumScaleMeters = roundedRiverBoulderMaximumScaleMeters,
            .scaleExponent = 1.55,
            .linearAlbedoRgb = sanitizeLinearAlbedoRgb(wetCobbleRgb),
            .roughness = static_cast<float>(std::lerp(0.46, 0.24, wetnessFraction)),
            .minimumRoughness = 0.22f,
            .maximumRoughness = 0.48f,
            .temperatureKelvin = volumeSample.temperatureKelvin,
            .normalAlignmentFraction = 0.55,
            .seatingEmbedFraction = 0.18,
        };
    }
    if (carbonateRubbleDensity > 0.06 && carbonateRubbleDensity >= angularTalusDensity) {
        return DetachedClastCandidateProfile{
            .categoryCode = microClutterCategoryCarbonateRubble,
            .densityWeight = std::clamp(carbonateRubbleDensity, 0.0, 1.0),
            .minimumScaleMeters = 0.18,
            .maximumScaleMeters = 0.88,
            .scaleExponent = 1.45,
            .linearAlbedoRgb = sanitizeLinearAlbedoRgb(volumeSample.linearAlbedoRgb),
            .roughness = std::clamp(volumeSample.roughness, 0.52f, 0.90f),
            .minimumRoughness = 0.48f,
            .maximumRoughness = 0.92f,
            .temperatureKelvin = volumeSample.temperatureKelvin,
            .normalAlignmentFraction = 0.62,
            .seatingEmbedFraction = 0.16,
        };
    }
    if (angularTalusDensity > 0.06) {
        return DetachedClastCandidateProfile{
            .categoryCode = microClutterCategoryAngularTalusBlock,
            .densityWeight = std::clamp(angularTalusDensity, 0.0, 1.0),
            .minimumScaleMeters = angularTalusBlockMinimumScaleMeters,
            .maximumScaleMeters = angularTalusBlockMaximumScaleMeters,
            .scaleExponent = 1.75,
            .linearAlbedoRgb = sanitizeLinearAlbedoRgb(volumeSample.linearAlbedoRgb),
            .roughness = std::clamp(volumeSample.roughness, 0.58f, 0.96f),
            .minimumRoughness = 0.55f,
            .maximumRoughness = 0.96f,
            .temperatureKelvin = volumeSample.temperatureKelvin,
            .normalAlignmentFraction = 0.68,
            .seatingEmbedFraction = 0.22,
        };
    }
    return {};
}

} // namespace derivean::engine::terrainArchetypes::detail
