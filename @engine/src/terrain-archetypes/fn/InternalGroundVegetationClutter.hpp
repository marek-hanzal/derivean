#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterLattice.hpp"
#include "terrain-archetypes/fn/InternalMicroClutterVolumeStackBridge.hpp"
#include "terrain-archetypes/schema/ArchetypeInstanceRecord.hpp"
#include "vector/fn/SphericalGeometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::uint64_t vegetationSurvivalHashSalt = 0x5645475355525631ULL;
inline constexpr std::size_t maximumGrassClumpTufts = 6U;

struct GrassClumpMemberCandidate {
    core::Vector3Double unitDirection{0.0, 1.0, 0.0};
    double scaleMeters = 0.32;
    std::uint64_t memberSeed = 0U;
};

struct GroundVegetationHabitabilitySample {
    double densityWeight = 0.0;
    double moistureFactor = 0.0;
    double lushnessFactor = 0.0;
    double turfClassWeight = 0.0;
};

[[nodiscard]] inline double evaluateGroundVegetationVisibilityWeight(const ArchetypeLodContext& lodContext) noexcept {
    const double safeDistanceMeters = sanitizeNonNegativeDouble(lodContext.distanceToObserverMeters);
    const double safeMetersPerPixel = sanitizeNonNegativeDouble(lodContext.metersPerPixel);
    if (lodContext.lodLevel > microClutterMaximumLodLevel ||
        safeDistanceMeters >= microClutterVegetationCutoffDistanceMeters ||
        safeMetersPerPixel >= microClutterVegetationCutoffMetersPerPixel) {
        return 0.0;
    }
    return std::clamp(
        (1.0 - evaluateHermiteSmoothStep(microClutterVegetationFadeStartDistanceMeters,
                                         microClutterVegetationCutoffDistanceMeters, safeDistanceMeters)) *
            (1.0 - evaluateHermiteSmoothStep(microClutterVegetationFadeStartMetersPerPixel,
                                             microClutterVegetationCutoffMetersPerPixel, safeMetersPerPixel)),
        0.0, 1.0);
}

// Pure physical ground-vegetation habitability gate driven by Pass 5 soil mantleCoverWeight, moisture, temperature
// (275..318 K), biomass, aridity, and slope (Budyko 1974; Bonan 2008; Kokaly et al. 2017; docs/credits.md):
// guarantees strictly zero grass on snow/ice, deserts, magma, impact craters, sheer cliffs, and submerged channels.
[[nodiscard]] inline GroundVegetationHabitabilitySample evaluateGroundVegetationHabitability(
    const WorldArchetypeContext& worldContext, const RegionalArchetypeWeights& regionalWeights,
    const ArchetypeVolumeSample& volumeSample, const core::Vector3Double& terrainNormalUnit,
    const core::Vector3Double& radialUpUnit, const MicroClutterGeologicalDrive& geologicalDrive = {}) noexcept {
    using namespace surfaceVolumetricTerrain;

    if (regionalWeights.isFallback || volumeSample.isFallbackGrey) {
        return {};
    }
    const double moltenWeight = static_cast<double>(
        regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)]);
    const double waterWeight =
        static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::LiquidWaterOcean)]);
    const double landWeight = std::clamp(
        1.0 - moltenWeight - waterWeight -
            static_cast<double>(regionalWeights.weights[archetypeIdentifierIndex(ArchetypeIdentifier::Fallback)]),
        0.0, 1.0);
    if (landWeight <= 0.05 || moltenWeight >= 0.05 || waterWeight >= 0.25) {
        return {};
    }

    const double snowIceCover =
        std::max(sanitizeClampedUnitDouble(static_cast<double>(volumeSample.snowIceCoverFraction)),
                 geologicalDrive.snowIceMantleWeight);
    const double surfaceIce = sanitizeClampedUnitDouble(worldContext.surfaceIceFraction);
    const double wetnessFraction = sanitizeClampedUnitDouble(static_cast<double>(volumeSample.wetnessFraction));
    const bool isExcludedSurface =
        volumeSample.primaryMatterClass == volumetricMatterSnowFirn ||
        volumeSample.primaryMatterClass == volumetricMatterGlacialBlueIce ||
        volumeSample.primaryMatterClass == volumetricMatterMoltenSilicateCrust ||
        geologicalDrive.surficialDepositKind == surficialDepositKindSnowMantle ||
        geologicalDrive.surficialDepositKind == surficialDepositKindGlacialIce ||
        (std::clamp(static_cast<double>(volumeSample.roughness), 0.05, 1.0) < 0.36 && wetnessFraction > 0.55) ||
        (wetnessFraction > 0.65 && volumeSample.primaryMatterClass != volumetricMatterOrganicTurfMoss);
    if (sanitizeNonNegativeDouble(worldContext.waterDepthMeters) > groundVegetationMaximumWaterDepthMeters ||
        sanitizeClampedUnitDouble(worldContext.surfaceLiquidFraction) > 0.01 ||
        volumeSample.moltenCrustWeight > 0.01f || snowIceCover >= 0.25 ||
        sanitizeNonNegativeDouble(static_cast<double>(volumeSample.snowCapThicknessMeters)) > 0.05 ||
        surfaceIce >= 0.25 || isExcludedSurface) {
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
    const double soilDepthSignal =
        evaluateHermiteSmoothStep(0.05, 0.30, sanitizeNonNegativeDouble(worldContext.soilThicknessMeters));
    const double substrateGate =
        std::max({turfClassWeight,
                  0.72 * evaluateMatterClassAffinity(volumeSample, volumetricMatterSoilClayLoam) * soilDepthSignal,
                  0.92 * geologicalDrive.soilMantleWeight});
    const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    const double biomassGate = evaluateHermiteSmoothStep(0.22, 0.70, vegetationCarbon);
    const double budykoAridityIndex = sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.0);
    const double aridityGate = 1.0 - evaluateHermiteSmoothStep(2.0, 3.6, budykoAridityIndex);
    if (!(substrateGate > 0.01) || !(biomassGate > 0.01) || !(aridityGate > 0.01)) {
        return {};
    }

    const double effectiveMoisture = std::max(
        {sanitizeClampedUnitDouble(worldContext.poreMoistureFraction),
         evaluateHermiteSmoothStep(0.0, livePrecipitationFullWetnessRateMetersPerSecond,
                                   sanitizeNonNegativeDouble(worldContext.livePrecipitationRateMetersPerSecond)),
         0.75 * evaluateHermiteSmoothStep(5.0, 45.0,
                                          sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond)),
         wetnessFraction,
         0.55 * (1.0 - evaluateHermiteSmoothStep(0.85, 1.85, budykoAridityIndex)) *
             evaluateHermiteSmoothStep(0.30, 0.80, vegetationCarbon)});
    const double moistureGate = evaluateHermiteSmoothStep(0.08, 0.35, effectiveMoisture);
    const double slopeGate =
        1.0 -
        evaluateHermiteSmoothStep(
            0.50, 0.85, computeTerrainSlopeGradient(terrainNormalUnit, radialUpUnit, worldContext.localSlopeGradient));
    const double combinedDensity =
        std::clamp(landWeight * thermalGate * substrateGate * biomassGate * aridityGate * moistureGate * slopeGate *
                       (1.0 - evaluateHermiteSmoothStep(0.05, 0.25, std::max(snowIceCover, surfaceIce))) *
                       (1.0 - 0.55 * evaluateHermiteSmoothStep(0.38, 0.65, wetnessFraction)),
                   0.0, 1.0);
    if (!(combinedDensity > 0.04)) {
        return {};
    }
    return {combinedDensity, moistureGate,
            std::clamp(0.40 * biomassGate + 0.30 * moistureGate + 0.15 * thermalGate + 0.15 * substrateGate, 0.0, 1.0),
            std::max(turfClassWeight, geologicalDrive.soilMantleWeight)};
}

// Emits a zero-allocation sheltered lee-side clump of 3..6 grass tufts driven by soil mantle cover & pocket shelter.
[[nodiscard]] inline std::size_t generateShelteredGrassClump(
    const PlanetFixedLatticeCandidate& anchor, const core::Vector3Double& surfacePositionMeters,
    double planetRadiusMeters, const WorldArchetypeContext& worldContext,
    const GroundVegetationHabitabilitySample& habitability, double visibilityWeight, std::uint64_t planetSeed,
    std::uint64_t clastStreamSalt, std::array<GrassClumpMemberCandidate, maximumGrassClumpTufts>& tuftsOut) noexcept {
    if (!(visibilityWeight > 0.0) || !(habitability.densityWeight > 0.0)) {
        return 0U;
    }
    const double shelterWeight = evaluateShelteredGrassPocketWeight(surfacePositionMeters, anchor.unitDirection,
                                                                    worldContext, planetSeed, clastStreamSalt);
    const double clumpProbability =
        std::clamp((visibilityWeight * habitability.densityWeight * (0.18 + 0.72 * shelterWeight)) /
                       std::max(anchor.dominantAxisCosine, 0.577),
                   0.0, 0.78);
    if (!(evaluateStratifiedCellSurvivalRoll(anchor.horizontalCell, anchor.verticalCell,
                                             mixSplitMix64Bits(anchor.cellSeed ^ vegetationSurvivalHashSalt)) <
          clumpProbability)) {
        return 0U;
    }

    core::Vector3Double eastTangent{}, northTangent{};
    core::computeLocalEastNorthTangents(anchor.unitDirection, eastTangent, northTangent);
    const double inverseRadius = 1.0 / std::max(planetRadiusMeters, 1.0);
    const double upperScaleMeters = std::lerp(0.38, groundVegetationTuftMaximumScaleMeters,
                                              std::clamp(habitability.lushnessFactor + 0.12 * shelterWeight, 0.0, 1.0));
    const std::size_t tuftCount =
        std::min(maximumGrassClumpTufts,
                 3U + static_cast<std::size_t>(mixSplitMix64Bits(anchor.cellSeed ^ 0x564547434E5431ULL) % 4U));

    for (std::size_t tuftIndex = 0U; tuftIndex < tuftCount; ++tuftIndex) {
        const std::uint64_t memberSeed = mixSplitMix64Bits(
            anchor.cellSeed ^ (0x5645474D454D30ULL + static_cast<std::uint64_t>(tuftIndex) * 0x9E3779B97F4A7C15ULL));
        const double radiusUnit = convertBitsToUnitDouble(mixSplitMix64Bits(memberSeed ^ 0x1111111111111111ULL));
        const double angleRadians =
            2.0 * std::numbers::pi * convertBitsToUnitDouble(mixSplitMix64Bits(memberSeed ^ 0x2222222222222222ULL));
        const double offsetMeters = tuftIndex == 0U ? (0.20 * radiusUnit) : std::lerp(0.38, 2.25, radiusUnit);
        const double minimumScale = tuftIndex == 0U ? 0.36 : groundVegetationTuftMinimumScaleMeters;
        const double maximumScale = tuftIndex == 0U ? upperScaleMeters : std::lerp(0.34, upperScaleMeters, 0.72);
        tuftsOut[tuftIndex] = {
            sanitizeUnitDirectionVector(core::addVectors(
                anchor.unitDirection,
                core::addVectors(
                    core::scaleVector(eastTangent, std::cos(angleRadians) * offsetMeters * inverseRadius),
                    core::scaleVector(northTangent, std::sin(angleRadians) * offsetMeters * inverseRadius)))),
            std::clamp(std::lerp(minimumScale, std::max(minimumScale, maximumScale),
                                 convertBitsToUnitDouble(mixSplitMix64Bits(memberSeed ^ 0x3333333333333333ULL))),
                       groundVegetationTuftMinimumScaleMeters, groundVegetationTuftMaximumScaleMeters),
            memberSeed};
    }
    return tuftCount;
}

[[nodiscard]] inline ArchetypeInstanceRecord buildGroundVegetationTuftRecord(
    const GrassClumpMemberCandidate& tuft, const core::Vector3Double& surfacePositionMeters,
    const core::Vector3Double& terrainNormalUnit, const ArchetypeVolumeSample& volumeSample,
    const GroundVegetationHabitabilitySample& habitability) noexcept {
    glm::vec3 baseAlbedoRgb = sanitizeLinearAlbedoRgb(volumeSample.linearAlbedoRgb);
    if (habitability.turfClassWeight < 0.50 && baseAlbedoRgb.r > baseAlbedoRgb.g) {
        baseAlbedoRgb =
            glm::mix(baseAlbedoRgb,
                     glm::mix(surfaceExplorer::tundraMossLichenAlbedoRgb, surfaceExplorer::humidMeadowGrassAlbedoRgb,
                              static_cast<float>(habitability.moistureFactor)),
                     static_cast<float>(0.35 * (1.0 - habitability.turfClassWeight)));
    }
    const float brightness = static_cast<float>(
        0.88 + 0.24 * convertBitsToUnitDouble(mixSplitMix64Bits(tuft.memberSeed ^ 0x5645475348414431ULL)));
    const float tintSigned = static_cast<float>(
        2.0 * convertBitsToUnitDouble(mixSplitMix64Bits(tuft.memberSeed ^ 0x56454754494E5431ULL)) - 1.0);
    const float moistureBias = static_cast<float>(0.04 * (habitability.moistureFactor - 0.5));
    const glm::vec3 chlorophyllScale{std::clamp(brightness * (1.0f - 0.03f * tintSigned - moistureBias), 0.85f, 1.15f),
                                     std::clamp(brightness * (1.0f + 0.03f * tintSigned + moistureBias), 0.85f, 1.15f),
                                     std::clamp(brightness * (1.0f - 0.02f * tintSigned), 0.85f, 1.15f)};
    const float tuftRoughness = std::clamp(
        static_cast<float>(
            std::lerp(0.80, 0.92, convertBitsToUnitDouble(mixSplitMix64Bits(tuft.memberSeed ^ 0x564547524F554731ULL))) -
            0.04 * sanitizeClampedUnitDouble(static_cast<double>(volumeSample.wetnessFraction))),
        0.78f, 0.92f);
    return {
        core::subtractVectors(surfacePositionMeters, core::scaleVector(tuft.unitDirection, 0.02 * tuft.scaleMeters)),
        sanitizeUnitDirectionVector(
            core::addVectors(core::scaleVector(terrainNormalUnit, 0.28), core::scaleVector(tuft.unitDirection, 0.72))),
        static_cast<float>(tuft.scaleMeters),
        static_cast<float>(2.0 * std::numbers::pi *
                           convertBitsToUnitDouble(mixSplitMix64Bits(tuft.memberSeed ^ 0x5645475941575231ULL))),
        microClutterCategoryGroundVegetationTuft,
        sanitizeLinearAlbedoRgb(baseAlbedoRgb * chlorophyllScale),
        tuftRoughness,
        volumeSample.temperatureKelvin,
        tuft.memberSeed};
}

} // namespace derivean::engine::terrainArchetypes::detail
