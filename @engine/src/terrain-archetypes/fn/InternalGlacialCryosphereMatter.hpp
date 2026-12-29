#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/schema/LocalFeatureArchetypeResult.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct GlacialCryosphereMatterResult {
    glm::vec3 linearAlbedoRgb = surfaceExplorer::alpineFineSnowpackAlbedoRgb;
    float roughness = 0.54f;
    float temperatureKelvin = 258.0f;
    float snowIceCoverFraction = 1.0f;
    float bareBedrockExposure = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSnowFirn;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterGlacialBlueIce;
    float secondaryMatterBlend = 0.08f;
};

// Shared Band A (true 3D normal) and Band B/C (macro normal) three-tone glacial cryosphere optical model
// (Wiscombe & Warren 1980 fine alpine snowpack; Warren 1982 compacted glacial blue-ice absorption; Kokaly et al. 2017
// USGS Spectral Library v7 crystalline bedrock & glacial moraine flour; docs/credits.md):
// 1. Bright matte wind-packed alpine snowpack / neve across horizontal glacier tops & icefield plateaus.
// 2. Electric deep sapphire -> luminous turquoise blue ice along crevasse walls, serac lips & ablation ogive bands.
// 3. Stark dark charcoal crystalline nunatak spires (with foliated granite ribs & snow couloirs) & dark moraines.
[[nodiscard]] inline GlacialCryosphereMatterResult evaluateGlacialCryosphereSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const GlacialCryospherePointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double baseTemperatureKelvin = sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, 258.0);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;

    // 1. Data-driven crystalline rock mineralogy with crisp foliated granite ribs & dark fractured joints.
    const double felsicShare = sanitizeClampedUnitDouble(worldContext.felsicFraction);
    const double basaltShare = sanitizeClampedUnitDouble(worldContext.basaltFraction);
    const double carbonateShare = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double compositionTotal = felsicShare + basaltShare + carbonateShare;
    const double normalizedFelsic = compositionTotal > 1.0e-6 ? (felsicShare / compositionTotal) : 0.62;
    const double normalizedBasalt = compositionTotal > 1.0e-6 ? (basaltShare / compositionTotal) : 0.34;
    const double normalizedCarbonate = compositionTotal > 1.0e-6 ? (carbonateShare / compositionTotal) : 0.04;

    const double macroSurfaceNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 64.0, seed ^ 0x474D415431ULL);
    const double mediumDetailNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 18.0, seed ^ 0x474D415432ULL);
    const double sastrugiWindNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 34.0, seed ^ 0x534153545231ULL);
    const double verticalJointStripe =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(core::Vector3Double{queryWorldPositionMeters.coordinateX,
                                                                         queryWorldPositionMeters.coordinateY * 0.22,
                                                                         queryWorldPositionMeters.coordinateZ},
                                                     26.0, seed ^ 0x4E554E4A4F31ULL);
    const double graniteFoliationRib =
        0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * ((queryElevationMeters - baseElevationMeters) / 28.0) +
                             2.2 * macroSurfaceNoise);

    const glm::vec3 nunatakFelsicRgb = glm::mix(
        darkFracturedGneissAlbedoRgb * 0.48f, coolFelsicGraniteAlbedoRgb * 0.64f,
        static_cast<float>(std::clamp(0.18 + 0.48 * verticalJointStripe + 0.34 * graniteFoliationRib, 0.0, 1.0)));
    const glm::vec3 nunatakBasaltRgb = glm::mix(
        freshMaficBasaltAlbedoRgb * 0.95f, darkFracturedGneissAlbedoRgb * 0.62f,
        static_cast<float>(std::clamp(0.15 + 0.55 * verticalJointStripe + 0.30 * mediumDetailNoise, 0.0, 1.0)));
    const glm::vec3 nunatakCarbonateRgb =
        glm::mix(weatheredKarstLimestoneAlbedoRgb * 0.55f, darkFracturedGneissAlbedoRgb * 0.78f,
                 static_cast<float>(0.35 + 0.45 * mediumDetailNoise));
    const float steepRockChiaroscuro =
        static_cast<float>(0.64 + 0.36 * evaluateHermiteSmoothStep(0.32, 0.78, clampedUpwardCosine));
    const glm::vec3 nunatakBedrockRgb =
        sanitizeLinearAlbedoRgb((nunatakFelsicRgb * static_cast<float>(normalizedFelsic) +
                                 nunatakBasaltRgb * static_cast<float>(normalizedBasalt) +
                                 nunatakCarbonateRgb * static_cast<float>(normalizedCarbonate)) *
                                steepRockChiaroscuro);

    std::uint8_t bedrockMatterClass = volumetricMatterIgneousGranite;
    if (normalizedBasalt >= normalizedFelsic && normalizedBasalt >= normalizedCarbonate) {
        bedrockMatterClass = volumetricMatterMaficCrystalline;
    } else if (normalizedCarbonate >= normalizedFelsic && normalizedCarbonate >= normalizedBasalt) {
        bedrockMatterClass = volumetricMatterCarbonateLimestone;
    }

    // 2. Wind-packed matte alpine snowpack & deep sapphire -> luminous turquoise blue glacial ice (Warren 1982).
    const glm::vec3 snowpackRgb =
        sanitizeLinearAlbedoRgb(alpineFineSnowpackAlbedoRgb * static_cast<float>(0.95 + 0.07 * sastrugiWindNoise));
    constexpr glm::vec3 deepCrevasseSapphireIceRgb{0.068f, 0.29f, 0.64f};
    constexpr glm::vec3 luminousTurquoiseGlacialIceRgb{0.24f, 0.57f, 0.75f};

    const double crevasseWallSteepness = 1.0 - evaluateHermiteSmoothStep(0.68, 0.91, clampedUpwardCosine);
    const double crevasseBlueSignal =
        std::clamp(std::max({evaluateHermiteSmoothStep(0.08, 0.50, pointSample.crevasseDepthFraction),
                             0.92 * crevasseWallSteepness *
                                 evaluateHermiteSmoothStep(0.04, 0.28, pointSample.crevasseDepthFraction),
                             0.82 * pointSample.crevasseRimWeight}),
                   0.0, 1.0);
    // Band-B-coherent glacier river ablation sheen & arcuate turquoise ogive chevrons across the active ice tongue.
    const double ablationBlueIceSignal =
        std::clamp(std::max(0.72 * pointSample.ogiveBlueIceFraction * (0.68 + 0.32 * macroSurfaceNoise),
                            0.22 * pointSample.tongueIceMask * (0.45 + 0.55 * macroSurfaceNoise)),
                   0.0, 0.78);
    const double blueIceExposure = std::clamp(std::max(crevasseBlueSignal, ablationBlueIceSignal), 0.0, 1.0);

    const float sapphireDepthFactor =
        static_cast<float>(std::clamp(evaluateHermiteSmoothStep(0.14, 0.74, pointSample.crevasseDepthFraction) *
                                          (0.58 + 0.42 * crevasseWallSteepness),
                                      0.0, 1.0));
    const glm::vec3 turquoiseRimRgb = glm::mix(
        compactedGlacialBlueIceAlbedoRgb, luminousTurquoiseGlacialIceRgb,
        static_cast<float>(0.40 + 0.60 * std::max(pointSample.crevasseRimWeight, pointSample.ogiveBlueIceFraction)));
    const glm::vec3 blueIceRgb = glm::mix(turquoiseRimRgb, deepCrevasseSapphireIceRgb, sapphireDepthFactor);

    glm::vec3 surfaceAlbedoRgb = glm::mix(snowpackRgb, blueIceRgb, static_cast<float>(blueIceExposure));
    float surfaceRoughness = std::lerp(0.54f, 0.21f, static_cast<float>(blueIceExposure));
    float snowIceCoverFraction = 1.0f;
    std::uint8_t primaryClass = blueIceExposure > 0.38 ? volumetricMatterGlacialBlueIce : volumetricMatterSnowFirn;
    std::uint8_t secondaryClass = blueIceExposure > 0.38 ? volumetricMatterSnowFirn : volumetricMatterGlacialBlueIce;
    float secondaryBlend = blueIceExposure > 0.38 ? static_cast<float>(1.0 - blueIceExposure)
                                                  : static_cast<float>(std::max(0.08, blueIceExposure));

    // 3. Dark angular lateral & medial moraine debris ribbons (unsorted till, volcanic ash & rock flour).
    const double rawMoraine = std::max(pointSample.medialMoraineWeight, pointSample.lateralMoraineWeight);
    const double moraineEdgeNoise = 0.08 * (mediumDetailNoise - 0.5);
    const double moraineCover = evaluateHermiteSmoothStep(0.14, 0.52, rawMoraine + moraineEdgeNoise);
    if (moraineCover > 1.0e-3) {
        const glm::vec3 baseMoraineTillRgb =
            glm::mix(glacialMoraineFlourAlbedoRgb * 0.38f, darkFracturedGneissAlbedoRgb * 0.62f, 0.52f);
        const glm::vec3 provenanceMoraineRgb = glm::mix(baseMoraineTillRgb, nunatakBedrockRgb * 1.10f, 0.38f) *
                                               static_cast<float>(0.84 + 0.30 * mediumDetailNoise);
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, provenanceMoraineRgb, static_cast<float>(moraineCover));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.90f, static_cast<float>(moraineCover));
        snowIceCoverFraction = static_cast<float>(1.0 - moraineCover);
        if (moraineCover > 0.40) {
            primaryClass = volumetricMatterTalusScree;
            secondaryClass = bedrockMatterClass;
            secondaryBlend = static_cast<float>(0.25 + 0.35 * (1.0 - moraineCover));
        }
    }

    // 4. Steep nunatak horn spires & glacially-scoured U-valley trimline walls shedding snow (with snowy couloirs!).
    const double windScourOffset = 0.045 * (sastrugiWindNoise - 0.5) + 0.14 * pointSample.couloirSnowMask;
    const double nunatakSteepShed = 1.0 - evaluateHermiteSmoothStep(0.60, 0.78, clampedUpwardCosine + windScourOffset);
    const double trimlineSteepShed =
        1.0 - evaluateHermiteSmoothStep(0.68, 0.85, clampedUpwardCosine + 0.04 * (sastrugiWindNoise - 0.5));
    const double nunatakRockMask = evaluateHermiteSmoothStep(0.12, 0.72, pointSample.nunatakExposure);
    const double rockExposure = std::clamp(
        std::max(nunatakRockMask * nunatakSteepShed, 0.95 * pointSample.wallRockTrimlineMask * trimlineSteepShed), 0.0,
        1.0);
    if (rockExposure > 1.0e-3) {
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, nunatakBedrockRgb, static_cast<float>(rockExposure));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.82f, static_cast<float>(rockExposure));
        snowIceCoverFraction = std::min(snowIceCoverFraction, static_cast<float>(1.0 - rockExposure));
        if (rockExposure > 0.45) {
            primaryClass = bedrockMatterClass;
            secondaryClass = volumetricMatterSnowFirn;
            secondaryBlend = static_cast<float>(1.0 - rockExposure);
        }
    }

    const double localTemperatureKelvin = baseTemperatureKelvin - 0.0065 * (queryElevationMeters - baseElevationMeters);
    return GlacialCryosphereMatterResult{
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(surfaceAlbedoRgb),
        .roughness = std::clamp(surfaceRoughness, 0.16f, 0.96f),
        .temperatureKelvin = static_cast<float>(std::max(localTemperatureKelvin, 50.0)),
        .snowIceCoverFraction = std::clamp(snowIceCoverFraction, 0.0f, 1.0f),
        // Keep 0.0 so Band B renders exact snow/blue-ice/moraine/nunatak optics without legacy column-base shell
        // override.
        .bareBedrockExposure = 0.0f,
        .stratigraphicBandPhase = static_cast<float>(std::clamp(0.5 + 0.5 * (macroSurfaceNoise - 0.5), 0.0, 1.0)),
        .primaryMatterClass = primaryClass,
        .secondaryMatterClass = secondaryClass,
        .secondaryMatterBlend = std::clamp(secondaryBlend, 0.0f, 1.0f),
    };
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateGlacialCryosphereTroughArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double threeDimensionalGate,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const GlacialCryosphereMacroSample macroSample =
        evaluateGlacialCryosphereMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
    const double sculptedElevationMeters = baseElevationMeters + macroSample.reliefMeters;
    const GlacialCryospherePointSample pointSample{
        .reliefMeters = macroSample.reliefMeters,
        .combinedWallCoordinate = macroSample.combinedWallCoordinate,
        .medialMoraineWeight = macroSample.medialMoraineWeight,
        .lateralMoraineWeight = macroSample.lateralMoraineWeight,
        .crevasseDepthFraction = macroSample.crevasseDepthFraction,
        .crevasseRimWeight = macroSample.crevasseRimWeight,
        .ogiveBlueIceFraction = macroSample.ogiveBlueIceFraction,
        .nunatakExposure = macroSample.nunatakExposure,
        .wallRockTrimlineMask = macroSample.wallRockTrimlineMask,
        .couloirSnowMask = macroSample.couloirSnowMask,
        .tongueIceMask = macroSample.tongueIceMask,
    };
    const GlacialCryosphereMatterResult surfaceMatter = evaluateGlacialCryosphereSurfaceMatter(
        queryPositionMeters, sculptedElevationMeters, macroSample.macroUpwardNormalCosine, pointSample, worldContext);
    const double threeDimensionalNyquist =
        evaluateWavelengthNyquistWeight(12.0, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));
    const double featureGate = std::max(evaluateHermiteSmoothStep(0.10, 0.42, macroSample.crevasseDepthFraction),
                                        evaluateHermiteSmoothStep(0.28, 0.68, macroSample.nunatakExposure));

    LocalFeatureArchetypeResult result{};
    result.volume = ArchetypeVolumeSample{
        .signedDistanceMeters = queryElevationMeters - sculptedElevationMeters,
        .linearAlbedoRgb = surfaceMatter.linearAlbedoRgb,
        .roughness = surfaceMatter.roughness,
        .temperatureKelvin = surfaceMatter.temperatureKelvin,
        .moltenCrustWeight = 0.0f,
        .wetnessFraction = 0.0f,
        .snowCapThicknessMeters = 0.0f,
        .biogenicCarbonateFraction =
            static_cast<float>(sanitizeClampedUnitDouble(worldContext.biogenicCarbonateFraction)),
        .primaryMatterClass = surfaceMatter.primaryMatterClass,
        .secondaryMatterClass = surfaceMatter.secondaryMatterClass,
        .secondaryMatterBlend = surfaceMatter.secondaryMatterBlend,
        .stratigraphicBandPhase = surfaceMatter.stratigraphicBandPhase,
        .snowIceCoverFraction = surfaceMatter.snowIceCoverFraction,
        .bareBedrockExposure = surfaceMatter.bareBedrockExposure,
        .threeDimensionalDetailAmplitudeMeters =
            static_cast<float>(2.4 * threeDimensionalNyquist * featureGate * threeDimensionalGate),
        .isFallbackGrey = false,
    };
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
