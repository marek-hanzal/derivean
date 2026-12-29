#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeDetail.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct CarbonateCascadeMatterResult {
    glm::vec3 linearAlbedoRgb{0.72f, 0.69f, 0.62f};
    float roughness = 0.64f;
    float temperatureKelvin = 288.0f;
    float wetnessFraction = 0.25f;
    float bareBedrockExposure = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterCarbonateLimestone;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterEvaporiteSalt;
    float secondaryMatterBlend = 0.20f;
};

// Shared Band A (true 3D normal) and Band B/C (macro normal) karst travertine cascade optical & material model
// (Kokaly et al. 2017 USGS Spectral Library v7 calcite/limestone; Pope & Fry 1997 clear turquoise water;
// Plummer & Busenberg 1982 carbonate precipitation; Bonan 2008 temperate woodland moss groundcover; docs/credits.md).
[[nodiscard]] inline CarbonateCascadeMatterResult evaluateCarbonateCascadeSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const CarbonateCascadePointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double baseTemperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double radialUnitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
            ? queryWorldPositionMeters
            : worldContext.unitDirection);

    const double macroNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 58.0, seed ^ 0x43414D415431ULL);
    const double mediumNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 16.0, seed ^ 0x43414D415432ULL);
    const double fineNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 4.5, seed ^ 0x43414D415433ULL);
    const double fluteWave =
        evaluateCarbonateCascadeCurtainFluteWave(queryWorldPositionMeters, radialUnitDirection, seed);

    const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    const double vegetationCoverFraction = evaluateHermiteSmoothStep(0.05, 0.32, vegetationCarbon);

    // 1. Flanking karst limestone valley slopes: lush multi-toned Plitvice forest & moss draping rolling hillsides
    //    (with weathered limestone outcrops only on genuine steep karst cliff bands); pale Pamukkale limestone if dry.
    const glm::vec3 barrenKarstRockRgb =
        glm::mix(glm::mix(paleLimestoneChalkAlbedoRgb * 0.90f, aridLimestoneBuffStrataAlbedoRgb * 0.94f,
                          static_cast<float>(0.35 + 0.45 * macroNoise)),
                 weatheredKarstLimestoneAlbedoRgb, static_cast<float>(0.25 + 0.35 * mediumNoise));
    const double hillsideCanopySlopeMask = evaluateHermiteSmoothStep(0.46, 0.72, clampedUpwardCosine);
    const glm::vec3 lushKarstForestRgb = glm::mix(
        glm::mix(borealConiferCanopyAlbedoRgb * 1.45f, temperateWoodlandCanopyAlbedoRgb * 1.32f,
                 static_cast<float>(0.35 + 0.55 * macroNoise)),
        glm::mix(humidMeadowGrassAlbedoRgb * 0.88f, tundraMossLichenAlbedoRgb * 0.90f,
                 static_cast<float>(0.35 + 0.45 * mediumNoise)),
        static_cast<float>(0.28 + 0.42 * evaluateHermiteSmoothStep(0.28, 0.78, 0.65 * mediumNoise + 0.35 * fineNoise)));
    const double hillsideCanopyWeight = vegetationCoverFraction * hillsideCanopySlopeMask;
    glm::vec3 hillsideAlbedoRgb =
        glm::mix(barrenKarstRockRgb, lushKarstForestRgb, static_cast<float>(hillsideCanopyWeight));
    hillsideAlbedoRgb *= static_cast<float>(0.86 + 0.18 * mediumNoise + 0.08 * fineNoise);
    float hillsideRoughness =
        std::lerp(limestoneBedrockRoughness, vegetationGroundcoverRoughness, static_cast<float>(hillsideCanopyWeight));
    std::uint8_t primaryClass =
        hillsideCanopyWeight > 0.50 ? volumetricMatterOrganicTurfMoss : volumetricMatterCarbonateLimestone;
    std::uint8_t secondaryClass =
        hillsideCanopyWeight > 0.50 ? volumetricMatterCarbonateLimestone : volumetricMatterSoilClayLoam;
    float secondaryBlend = static_cast<float>(std::clamp(0.24 + 0.22 * (1.0 - hillsideCanopySlopeMask), 0.0, 1.0));

    // 2. Curved chalky ivory-cream travertine rimstone dams & warm damp fluted waterfall aprons.
    constexpr glm::vec3 sunlitIvoryTravertineRgb{0.76f, 0.72f, 0.64f};
    constexpr glm::vec3 dampFlutedTravertineRgb{0.58f, 0.52f, 0.42f};
    constexpr glm::vec3 shadowedFluteGrooveRgb{0.42f, 0.37f, 0.29f};
    const double fluteRidgeFactor = 0.5 + 0.5 * fluteWave;
    const glm::vec3 flutedWallTravertineRgb =
        glm::mix(shadowedFluteGrooveRgb, glm::mix(dampFlutedTravertineRgb, sunlitIvoryTravertineRgb * 0.96f, 0.44f),
                 static_cast<float>(0.32 + 0.58 * fluteRidgeFactor));
    const glm::vec3 rimstoneLipTravertineRgb =
        glm::mix(dampFlutedTravertineRgb, sunlitIvoryTravertineRgb,
                 static_cast<float>(0.72 + 0.22 * evaluateHermiteSmoothStep(0.20, 0.85, fineNoise)));

    const double travertineWeight = std::clamp(
        std::max({pointSample.corridorInteriorMask, pointSample.travertineRimMask, pointSample.damCurtainWallMask}),
        0.0, 1.0);
    const double wallCurtainRatio =
        std::clamp(pointSample.damCurtainWallMask * (1.0 - 0.62 * pointSample.travertineRimMask) +
                       (1.0 - evaluateHermiteSmoothStep(0.55, 0.85, clampedUpwardCosine)) *
                           pointSample.corridorInteriorMask * 0.40,
                   0.0, 1.0);
    glm::vec3 travertineAlbedoRgb =
        glm::mix(rimstoneLipTravertineRgb, flutedWallTravertineRgb, static_cast<float>(wallCurtainRatio));
    float travertineRoughness = std::lerp(0.64f, 0.52f, static_cast<float>(wallCurtainRatio));
    float travertineWetness = static_cast<float>(std::lerp(0.14, 0.48, wallCurtainRatio));

    // Subtle damp Plitvice moss accents clinging to outer damp rimstone shoulders & waterfall flank rocks.
    const double mossPatchNoise = evaluateHermiteSmoothStep(0.32, 0.72, 0.55 * mediumNoise + 0.45 * fineNoise);
    const double shoulderMossWeight = vegetationCoverFraction * mossPatchNoise *
                                      evaluateHermiteSmoothStep(0.36, 0.88, pointSample.lateralNormalizedDistance) *
                                      (1.0 - pointSample.poolWaterMask) * (1.0 - pointSample.spillwayWaterfallMask) *
                                      (1.0 - 0.62 * pointSample.travertineRimMask);
    if (shoulderMossWeight > 1.0e-3) {
        const glm::vec3 dampRimMossRgb = glm::mix(tundraMossLichenAlbedoRgb * 0.88f, humidMeadowGrassAlbedoRgb * 0.90f,
                                                  static_cast<float>(0.40 + 0.45 * macroNoise));
        travertineAlbedoRgb =
            glm::mix(travertineAlbedoRgb, dampRimMossRgb, static_cast<float>(0.72 * shoulderMossWeight));
        travertineRoughness = std::lerp(travertineRoughness, 0.85f, static_cast<float>(shoulderMossWeight));
    }

    glm::vec3 surfaceAlbedoRgb = glm::mix(hillsideAlbedoRgb, travertineAlbedoRgb, static_cast<float>(travertineWeight));
    float surfaceRoughness = std::lerp(hillsideRoughness, travertineRoughness, static_cast<float>(travertineWeight));
    float wetnessFraction = static_cast<float>(travertineWetness * travertineWeight);
    if (travertineWeight > 0.45) {
        primaryClass = volumetricMatterCarbonateLimestone;
        secondaryClass = volumetricMatterEvaporiteSalt;
        secondaryBlend = static_cast<float>(std::clamp(0.18 + 0.28 * pointSample.travertineRimMask, 0.0, 1.0));
    }

    // 3. Mirror-flat rimstone pool surfaces: luminous Plitvice emerald-turquoise interiors brightening to milky
    //    calcite aquamarine near shallow travertine rims (roughness = 0.06, wetnessFraction = 1.0 -> specular mirror!).
    constexpr glm::vec3 deepPlitviceTurquoiseRgb{0.055f, 0.37f, 0.44f};
    constexpr glm::vec3 shallowCalciteAquamarineRgb{0.16f, 0.57f, 0.59f};
    const double poolWeight =
        std::clamp(pointSample.poolWaterMask * evaluateHermiteSmoothStep(0.82, 0.95, clampedUpwardCosine), 0.0, 1.0);
    if (poolWeight > 1.0e-3) {
        const double poolShallowMix = std::clamp(
            0.72 * pointSample.poolShallowRimFactor + 0.18 * pointSample.poolToneSeed + 0.12 * mediumNoise, 0.0, 1.0);
        const glm::vec3 poolAlbedoRgb =
            glm::mix(deepPlitviceTurquoiseRgb, shallowCalciteAquamarineRgb, static_cast<float>(poolShallowMix));
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, poolAlbedoRgb, static_cast<float>(poolWeight));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.06f, static_cast<float>(poolWeight));
        wetnessFraction = std::lerp(wetnessFraction, 1.0f, static_cast<float>(poolWeight));
        if (poolWeight > 0.45) {
            primaryClass = volumetricMatterCarbonateLimestone;
            secondaryClass = volumetricMatterEvaporiteSalt;
            secondaryBlend = 0.25f;
        }
    }

    // 4. Aerated silky waterfall spillway curtains & frothy plunge splash plumes descending curved dam lips.
    constexpr glm::vec3 aeratedSpillwayAquaRgb{0.58f, 0.78f, 0.82f};
    constexpr glm::vec3 frothyWhiteCrestRgb{0.80f, 0.90f, 0.92f};
    const double waterfallStreakWeight =
        std::clamp(pointSample.spillwayWaterfallMask * (0.72 + 0.28 * fluteRidgeFactor), 0.0, 1.0);
    const double combinedCascadeFoamWeight =
        std::clamp(std::max(waterfallStreakWeight, 0.86 * pointSample.waterfallSplashMask), 0.0, 1.0);
    if (combinedCascadeFoamWeight > 1.0e-3) {
        const double frothBrightening =
            std::clamp(0.48 * pointSample.waterfallSplashMask + 0.34 * fluteRidgeFactor + 0.18 * fineNoise, 0.0, 1.0);
        const glm::vec3 spillwayRgb =
            glm::mix(aeratedSpillwayAquaRgb, frothyWhiteCrestRgb, static_cast<float>(frothBrightening));
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, spillwayRgb, static_cast<float>(combinedCascadeFoamWeight));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.14f, static_cast<float>(combinedCascadeFoamWeight));
        wetnessFraction = std::lerp(wetnessFraction, 0.95f, static_cast<float>(combinedCascadeFoamWeight));
    }

    const double localTemperatureKelvin = baseTemperatureKelvin - 0.0065 * (queryElevationMeters - baseElevationMeters);
    return CarbonateCascadeMatterResult{
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(surfaceAlbedoRgb),
        .roughness = std::clamp(surfaceRoughness, 0.05f, 0.96f),
        .temperatureKelvin = static_cast<float>(std::max(localTemperatureKelvin, 50.0)),
        .wetnessFraction = std::clamp(wetnessFraction, 0.0f, 1.0f),
        .bareBedrockExposure = 0.0f,
        .stratigraphicBandPhase = static_cast<float>(std::clamp(0.5 + 0.42 * fluteWave, 0.0, 1.0)),
        .primaryMatterClass = primaryClass,
        .secondaryMatterClass = secondaryClass,
        .secondaryMatterBlend = std::clamp(secondaryBlend, 0.0f, 1.0f),
    };
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateCarbonateCascadeTerraceArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double threeDimensionalGate,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const CarbonateCascadeMacroSample macroSample =
        evaluateCarbonateCascadeMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
    const double sculptedElevationMeters = baseElevationMeters + macroSample.reliefMeters;
    const CarbonateCascadePointSample pointSample{
        .reliefMeters = macroSample.reliefMeters,
        .cascadeFloorElevationOffsetMeters = macroSample.cascadeFloorElevationOffsetMeters,
        .corridorInteriorMask = macroSample.corridorInteriorMask,
        .poolWaterMask = macroSample.poolWaterMask,
        .poolShallowRimFactor = macroSample.poolShallowRimFactor,
        .travertineRimMask = macroSample.travertineRimMask,
        .damCurtainWallMask = macroSample.damCurtainWallMask,
        .spillwayWaterfallMask = macroSample.spillwayWaterfallMask,
        .waterfallSplashMask = macroSample.waterfallSplashMask,
        .rimstoneLipElevationOffsetMeters = macroSample.rimstoneLipElevationOffsetMeters,
        .flutePhase = macroSample.flutePhase,
        .poolToneSeed = macroSample.poolToneSeed,
        .effectiveUpslopeMeters = macroSample.effectiveUpslopeMeters,
        .lateralNormalizedDistance = macroSample.lateralNormalizedDistance,
    };
    const CarbonateCascadeMatterResult surfaceMatter = evaluateCarbonateCascadeSurfaceMatter(
        queryPositionMeters, sculptedElevationMeters, macroSample.macroUpwardNormalCosine, pointSample, worldContext);
    const double nyquist =
        evaluateWavelengthNyquistWeight(12.5, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
    const double curtainGate = evaluateHermiteSmoothStep(0.18, 0.72, macroSample.damCurtainWallMask) *
                               macroSample.corridorInteriorMask *
                               (1.0 - evaluateHermiteSmoothStep(0.05, 0.30, macroSample.poolWaterMask));

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - sculptedElevationMeters,
        .linearAlbedoRgb = surfaceMatter.linearAlbedoRgb,
        .roughness = surfaceMatter.roughness,
        .temperatureKelvin = surfaceMatter.temperatureKelvin,
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = surfaceMatter.wetnessFraction,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .primaryMatterClass = surfaceMatter.primaryMatterClass,
        .secondaryMatterClass = surfaceMatter.secondaryMatterClass,
        .secondaryMatterBlend = surfaceMatter.secondaryMatterBlend,
        .stratigraphicBandPhase = surfaceMatter.stratigraphicBandPhase,
        .snowIceCoverFraction = 0.0f,
        .bareBedrockExposure = 0.0f,
        .threeDimensionalDetailAmplitudeMeters = static_cast<float>(2.0 * nyquist * curtainGate * threeDimensionalGate),
        .isFallbackGrey = false,
    };
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
