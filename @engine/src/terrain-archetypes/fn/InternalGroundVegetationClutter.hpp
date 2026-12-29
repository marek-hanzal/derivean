#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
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
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::uint64_t vegetationSurvivalHashSalt = 0x5645475355525631ULL;

// Physical ground-vegetation visibility gate: 0..80 m with smooth fade-out 50 m -> 80 m (zero allocations past cutoff).
[[nodiscard]] inline double evaluateGroundVegetationVisibilityWeight(const ArchetypeLodContext& lodContext) noexcept {
    if (lodContext.lodLevel > microClutterMaximumLodLevel) {
        return 0.0;
    }
    const double safeDistanceMeters = sanitizeNonNegativeDouble(lodContext.distanceToObserverMeters);
    const double safeMetersPerPixel = sanitizeNonNegativeDouble(lodContext.metersPerPixel);
    if (safeDistanceMeters >= microClutterVegetationCutoffDistanceMeters ||
        safeMetersPerPixel >= microClutterVegetationCutoffMetersPerPixel) {
        return 0.0;
    }
    const double distanceWeight =
        1.0 - evaluateHermiteSmoothStep(microClutterVegetationFadeStartDistanceMeters,
                                        microClutterVegetationCutoffDistanceMeters, safeDistanceMeters);
    const double pixelWeight =
        1.0 - evaluateHermiteSmoothStep(microClutterVegetationFadeStartMetersPerPixel,
                                        microClutterVegetationCutoffMetersPerPixel, safeMetersPerPixel);
    return std::clamp(distanceWeight * pixelWeight, 0.0, 1.0);
}

struct GroundVegetationHabitabilitySample {
    double densityWeight = 0.0;
    double moistureFactor = 0.0;
    double lushnessFactor = 0.0;
    double turfClassWeight = 0.0;
};

// Pure physical ground-vegetation habitability gate (Budyko 1974; Bonan 2008; Kokaly et al. 2017; docs/credits.md):
// zero hardcoded biomes — driven by 275..318 K temperature, soil/turf cover, biomass, moisture/aridity, and slope.
[[nodiscard]] inline GroundVegetationHabitabilitySample evaluateGroundVegetationHabitability(
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    const ArchetypeVolumeSample& volumeSample, const core::Vector3Double& terrainNormalUnit,
    const core::Vector3Double& radialUpUnit) noexcept {
    using namespace surfaceVolumetricTerrain;

    if (regionalWeights.isFallback || volumeSample.isFallbackGrey) {
        return {};
    }
    const double moltenWeight = static_cast<double>(
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)]);
    const double waterWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)]);
    const double fallbackWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)]);
    const double landWeight = std::clamp(1.0 - moltenWeight - waterWeight - fallbackWeight, 0.0, 1.0);
    if (landWeight <= 0.05 || moltenWeight >= 0.05 || waterWeight >= 0.25) {
        return {};
    }

    const double snowIceCover = sanitizeClampedUnitDouble(static_cast<double>(volumeSample.snowIceCoverFraction));
    const double surfaceIce = sanitizeClampedUnitDouble(worldContext.surfaceIceFraction);
    const double wetnessFraction = sanitizeClampedUnitDouble(static_cast<double>(volumeSample.wetnessFraction));
    const double surfaceRoughness = std::clamp(static_cast<double>(volumeSample.roughness), 0.05, 1.0);
    const bool isExcludedMatter = volumeSample.primaryMatterClass == volumetricMatterSnowFirn ||
                                  volumeSample.primaryMatterClass == volumetricMatterGlacialBlueIce ||
                                  volumeSample.primaryMatterClass == volumetricMatterMoltenSilicateCrust;
    const bool isSubmergedChannelBed =
        (surfaceRoughness < 0.36 && wetnessFraction > 0.55) ||
        (wetnessFraction > 0.65 && volumeSample.primaryMatterClass != volumetricMatterOrganicTurfMoss);
    if (sanitizeNonNegativeDouble(worldContext.waterDepthMeters) > groundVegetationMaximumWaterDepthMeters ||
        sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction) > 0.01 ||
        volumeSample.moltenCrustWeight > 0.01f || snowIceCover >= 0.25 ||
        sanitizeNonNegativeDouble(static_cast<double>(volumeSample.snowCapThicknessMeters)) > 0.05 ||
        surfaceIce >= 0.25 || isExcludedMatter || isSubmergedChannelBed) {
        return {};
    }

    const double localTemperatureKelvin =
        sanitizeFiniteDouble(static_cast<double>(volumeSample.temperatureKelvin), defaultSurfaceTemperatureKelvin);
    if (localTemperatureKelvin <= groundVegetationMinimumTemperatureKelvin ||
        localTemperatureKelvin >= groundVegetationMaximumTemperatureKelvin) {
        return {};
    }
    const double thermalGate =
        evaluateHermiteSmoothStep(groundVegetationMinimumTemperatureKelvin,
                                  groundVegetationMinimumTemperatureKelvin + 3.0, localTemperatureKelvin) *
        (1.0 - evaluateHermiteSmoothStep(groundVegetationMaximumTemperatureKelvin - 8.0,
                                         groundVegetationMaximumTemperatureKelvin, localTemperatureKelvin));

    const double turfClassWeight = evaluateMatterClassAffinity(volumeSample, volumetricMatterOrganicTurfMoss);
    const double soilClassWeight = evaluateMatterClassAffinity(volumeSample, volumetricMatterSoilClayLoam);
    const double soilDepthSignal =
        evaluateHermiteSmoothStep(0.05, 0.30, sanitizeNonNegativeDouble(worldContext.soilThicknessMeters));
    const double substrateGate = std::max(turfClassWeight, 0.72 * soilClassWeight * soilDepthSignal);
    const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    const double biomassGate = evaluateHermiteSmoothStep(0.22, 0.70, vegetationCarbon);
    const double budykoAridityIndex = sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.0);
    const double aridityGate = 1.0 - evaluateHermiteSmoothStep(2.0, 3.6, budykoAridityIndex);
    if (!(substrateGate > 0.01) || !(biomassGate > 0.01) || !(aridityGate > 0.01)) {
        return {};
    }

    const double precipitationWetness =
        evaluateHermiteSmoothStep(0.0, livePrecipitationFullWetnessRateMetersPerSecond,
                                  sanitizeNonNegativeDouble(worldContext.livePrecipitationRateMetersPerSecond));
    const double runoffMoisture =
        0.75 * evaluateHermiteSmoothStep(5.0, 45.0,
                                         sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond));
    const double climaticHumidity = (1.0 - evaluateHermiteSmoothStep(0.85, 1.85, budykoAridityIndex)) *
                                    evaluateHermiteSmoothStep(0.30, 0.80, vegetationCarbon);
    const double effectiveMoisture =
        std::max({sanitizeClampedUnitDouble(worldContext.poreMoistureFraction), precipitationWetness, runoffMoisture,
                  wetnessFraction, 0.55 * climaticHumidity});
    const double moistureGate = evaluateHermiteSmoothStep(0.08, 0.35, effectiveMoisture);
    const double slopeGate =
        1.0 -
        evaluateHermiteSmoothStep(
            0.50, 0.85, computeTerrainSlopeGradient(terrainNormalUnit, radialUpUnit, worldContext.localSlopeGradient));
    const double snowAttenuation = 1.0 - evaluateHermiteSmoothStep(0.05, 0.25, std::max(snowIceCover, surfaceIce));
    const double dampAttenuation = 1.0 - 0.55 * evaluateHermiteSmoothStep(0.38, 0.65, wetnessFraction);
    const double combinedDensity = std::clamp(landWeight * thermalGate * substrateGate * biomassGate * aridityGate *
                                                  moistureGate * slopeGate * snowAttenuation * dampAttenuation,
                                              0.0, 1.0);
    if (!(combinedDensity > 0.04)) {
        return {};
    }
    return GroundVegetationHabitabilitySample{
        .densityWeight = combinedDensity,
        .moistureFactor = moistureGate,
        .lushnessFactor = std::clamp(0.45 * biomassGate + 0.35 * moistureGate + 0.20 * thermalGate, 0.0, 1.0),
        .turfClassWeight = turfClassWeight,
    };
}

[[nodiscard]] inline bool tryBuildGroundVegetationInstance(
    const PlanetFixedLatticeCandidate& candidate, const core::Vector3Double& surfacePositionMeters,
    const core::Vector3Double& terrainNormalUnit, const WorldArchetypeContext& worldContext,
    const RegionalArchetypeWeights& regionalWeights, const ArchetypeVolumeSample& volumeSample, double visibilityWeight,
    ArchetypeInstanceRecord& instanceOut) noexcept {
    if (!(visibilityWeight > 0.0)) {
        return false;
    }
    const GroundVegetationHabitabilitySample habitability = evaluateGroundVegetationHabitability(
        worldContext, regionalWeights, volumeSample, terrainNormalUnit, candidate.unitDirection);
    if (!(habitability.densityWeight > 0.0)) {
        return false;
    }
    const double survivalRoll =
        evaluateStratifiedCellSurvivalRoll(candidate.horizontalCell, candidate.verticalCell,
                                           mixSplitMix64Bits(candidate.cellSeed ^ vegetationSurvivalHashSalt));
    if (!(survivalRoll <
          std::clamp((visibilityWeight * habitability.densityWeight) / std::max(candidate.dominantAxisCosine, 0.577),
                     0.0, 1.0))) {
        return false;
    }

    const double upperScaleMeters =
        std::lerp(0.38, groundVegetationTuftMaximumScaleMeters, habitability.lushnessFactor);
    const double scaleMeters =
        std::lerp(groundVegetationTuftMinimumScaleMeters, upperScaleMeters,
                  convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x5645475343414C31ULL)));
    const double yawRadians =
        2.0 * std::numbers::pi * convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x5645475941575231ULL));

    glm::vec3 baseAlbedoRgb = sanitizeLinearAlbedoRgb(volumeSample.linearAlbedoRgb);
    if (habitability.turfClassWeight < 0.50 && baseAlbedoRgb.r > baseAlbedoRgb.g) {
        const glm::vec3 woodlandAnchorRgb =
            glm::mix(surfaceExplorer::tundraMossLichenAlbedoRgb, surfaceExplorer::humidMeadowGrassAlbedoRgb,
                     static_cast<float>(habitability.moistureFactor));
        baseAlbedoRgb =
            glm::mix(baseAlbedoRgb, woodlandAnchorRgb, static_cast<float>(0.35 * (1.0 - habitability.turfClassWeight)));
    }
    const float brightnessVariance = static_cast<float>(
        0.88 + 0.24 * convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x5645475348414431ULL)));
    const float tintSigned = static_cast<float>(
        2.0 * convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x56454754494E5431ULL)) - 1.0);
    const float moistureTintBias = static_cast<float>(0.04 * (habitability.moistureFactor - 0.5));
    const glm::vec3 chlorophyllChannelScale{
        std::clamp(brightnessVariance * (1.0f - 0.03f * tintSigned - moistureTintBias), 0.85f, 1.15f),
        std::clamp(brightnessVariance * (1.0f + 0.03f * tintSigned + moistureTintBias), 0.85f, 1.15f),
        std::clamp(brightnessVariance * (1.0f - 0.02f * tintSigned), 0.85f, 1.15f),
    };
    const float tuftRoughness = std::clamp(
        static_cast<float>(
            std::lerp(0.80, 0.92,
                      convertBitsToUnitDouble(mixSplitMix64Bits(candidate.cellSeed ^ 0x564547524F554731ULL))) -
            0.04 * sanitizeClampedUnitDouble(static_cast<double>(volumeSample.wetnessFraction))),
        0.78f, 0.92f);

    instanceOut = ArchetypeInstanceRecord{
        .positionMeters = core::subtractVectors(surfacePositionMeters,
                                                core::scaleVector(candidate.unitDirection, 0.02 * scaleMeters)),
        .normalUnit = sanitizeUnitDirectionVector(core::addVectors(core::scaleVector(terrainNormalUnit, 0.28),
                                                                   core::scaleVector(candidate.unitDirection, 0.72))),
        .scaleMeters = static_cast<float>(scaleMeters),
        .yawRadians = static_cast<float>(yawRadians),
        .categoryCode = microClutterCategoryGroundVegetationTuft,
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(baseAlbedoRgb * chlorophyllChannelScale),
        .roughness = tuftRoughness,
        .temperatureKelvin = volumeSample.temperatureKelvin,
        .deterministicSeed = candidate.cellSeed,
    };
    return true;
}

} // namespace derivean::engine::terrainArchetypes::detail
