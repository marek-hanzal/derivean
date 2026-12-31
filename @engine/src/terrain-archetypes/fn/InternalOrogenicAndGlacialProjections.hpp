#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/fn/InternalGlacialCryosphereField.hpp"
#include "terrain-archetypes/fn/InternalMatterOpticalProjection.hpp"
#include "terrain-archetypes/fn/InternalOrogenicFoldBeltField.hpp"
#include "terrain-archetypes/schema/ArchetypeSurfaceMatterSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Layer 5 projection for alpine fold-belt relief composing Layer 1 bedrock mineralogy/lapse temperature with Layer 4
// shared debris, biosphere meadow, and cryosphere snowpack/couloir operators (Kokaly et al. 2017 USGS v7).
[[nodiscard]] inline ArchetypeSurfaceMatterSample projectOrogenicFoldBeltSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const OrogenicReliefPointSample& pointSample, const WorldArchetypeContext& worldContext,
    bool applyFineFoliationPerturbation = false) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceExplorer;

    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const double rawFoliation = sanitizeClampedUnitDouble(pointSample.foliationPhase);
    const double clampedFoliation =
        applyFineFoliationPerturbation
            ? std::clamp(0.78 * rawFoliation + 0.22 * (0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(
                                                                       queryWorldPositionMeters, 34.0,
                                                                       worldContext.planetSeed ^ 0x464F4C39ULL)),
                         0.0, 1.0)
            : rawFoliation;
    const double clampedTalus = sanitizeClampedUnitDouble(pointSample.talusApronWeight);
    const double clampedCirque = sanitizeClampedUnitDouble(pointSample.cirqueBowlWeight);
    const double clampedCouloir = sanitizeClampedUnitDouble(pointSample.couloirConcavity);
    const double clampedButtress = sanitizeClampedUnitDouble(pointSample.buttressExposure);
    const double clampedBench = sanitizeClampedUnitDouble(pointSample.structuralBenchMask);

    const BedrockMineralogyShares mineralogy = extractNormalizedBedrockMineralogy(worldContext, 0.72, 0.22, 0.06);
    const double localTemperatureKelvin = evaluateLapseRateTemperatureKelvin(worldContext, queryElevationMeters);
    const MultiScaleSurfaceNoiseSample noise =
        sampleThreeScaleSurfaceNoise(queryWorldPositionMeters, worldContext.planetSeed, 48.0, 24.0, 14.0,
                                     0x524F434B31ULL, 0x54414C555331ULL, 0x524F434B32ULL);
    const float bandFloat =
        static_cast<float>(std::clamp(0.50 * clampedFoliation + 0.30 * noise.coarse + 0.20 * noise.fine, 0.0, 1.0));
    const float chiaroscuro =
        static_cast<float>(0.72 + 0.28 * evaluateHermiteSmoothStep(0.42, 0.85, clampedUpwardCosine));
    const glm::vec3 rawFelsic =
        (bandFloat < 0.68f
             ? glm::mix(darkFracturedGneissAlbedoRgb * 0.74f, darkFracturedGneissAlbedoRgb * 1.05f, bandFloat / 0.68f)
             : glm::mix(darkFracturedGneissAlbedoRgb * 1.05f, coolFelsicGraniteAlbedoRgb * 0.86f,
                        (bandFloat - 0.68f) / 0.32f)) *
        chiaroscuro;
    const float veinWeight =
        static_cast<float>(0.22 * evaluateHermiteSmoothStep(0.64, 0.94, noise.coarse) * (1.0 - clampedUpwardCosine));
    const glm::vec3 bedrockAlbedo = blendBedrockMineralogyAlbedoLinear(
        mineralogy, glm::mix(rawFelsic, weatheredMaficRegolithAlbedoRgb * 0.88f, veinWeight),
        glm::mix(freshMaficBasaltAlbedoRgb, weatheredMaficRegolithAlbedoRgb * 0.75f, 0.20f + 0.80f * bandFloat) *
            (0.75f + 0.25f * chiaroscuro),
        glm::mix(weatheredKarstLimestoneAlbedoRgb, paleLimestoneChalkAlbedoRgb, bandFloat) *
            (0.76f + 0.24f * chiaroscuro),
        static_cast<float>(std::clamp(1.0 - 0.24 * clampedCouloir + 0.14 * clampedButtress, 0.72, 1.18)));

    ArchetypeSurfaceMatterSample surface{
        .linearAlbedoRgb = bedrockAlbedo,
        .roughness =
            static_cast<float>(mineralogy.normalizedFelsic *
                                   std::lerp(0.86, static_cast<double>(felsicGraniteRoughness), clampedFoliation) +
                               mineralogy.normalizedCarbonate * static_cast<double>(limestoneBedrockRoughness) +
                               mineralogy.normalizedMafic * static_cast<double>(freshMaficBasaltRoughness)),
        .stratigraphicBandPhase = bandFloat,
        .primaryMatterClass = mineralogy.dominantVolumetricBedrockClass,
        .secondaryMatterClass = mineralogy.dominantVolumetricBedrockClass,
    };

    const double talusCover = std::clamp(clampedTalus * evaluateHermiteSmoothStep(0.70, 0.84, clampedUpwardCosine) *
                                             (1.0 - 0.45 * evaluateHermiteSmoothStep(0.92, 0.99, clampedUpwardCosine)),
                                         0.0, 1.0);
    overlayGravitationalDebris(
        surface, talusCover,
        sanitizeLinearAlbedoRgb(glm::mix(bedrockAlbedo * 1.18f, glacialMoraineFlourAlbedoRgb * 0.42f,
                                         static_cast<float>(0.34 + 0.28 * noise.medium))),
        0.90f, mineralogy.dominantVolumetricBedrockClass);
    if (talusCover <= 0.45) {
        surface.secondaryMatterBlend = static_cast<float>(talusCover);
    }

    const double valleyFloorWeight = sanitizeClampedUnitDouble(pointSample.valleyFloorWeight);
    const double channelBenchWeight = sanitizeClampedUnitDouble(pointSample.channelBenchWeight);
    const double valleyMeadowAllowanceKelvin = 1.6 * std::max(valleyFloorWeight, channelBenchWeight);
    const float meadowLushness = static_cast<float>(std::clamp(
        0.25 + 0.75 * evaluateHermiteSmoothStep(274.8, 278.4, localTemperatureKelvin + valleyMeadowAllowanceKelvin),
        0.0, 1.0));
    const double baseMeadowWeight = evaluateHermiteSmoothStep(273.6, 276.8, localTemperatureKelvin) *
                                    evaluateHermiteSmoothStep(0.72, 0.86, clampedUpwardCosine);
    const double valleyCorridorMeadowWeight =
        evaluateHermiteSmoothStep(272.4, 275.4, localTemperatureKelvin + valleyMeadowAllowanceKelvin) *
        evaluateHermiteSmoothStep(0.76, 0.90, clampedUpwardCosine) *
        evaluateHermiteSmoothStep(0.30, 0.72, std::max(valleyFloorWeight, 0.85 * channelBenchWeight));
    overlayBiosphereGroundcover(
        surface, std::max(baseMeadowWeight, valleyCorridorMeadowWeight),
        evaluateBiosphereSupplyFraction(worldContext, 0.05, 0.45),
        glm::mix(tundraMossLichenAlbedoRgb, humidMeadowGrassAlbedoRgb, meadowLushness), vegetationGroundcoverRoughness,
        talusCover > 0.35 ? surfaceMatterClassTalusScree : mineralogy.dominantVolumetricBedrockClass);

    const double windScour = 0.044 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 46.0,
                                                                      worldContext.planetSeed ^ 0x534E4F5731ULL);
    const double snowClimate =
        evaluateCryosphereClimateSupply(worldContext, localTemperatureKelvin, 270.8, 274.4, 10.0, 80.0, 0.0, 0.0, true);
    const double sheerWallCutoff = evaluateHermiteSmoothStep(0.505, 0.60, clampedUpwardCosine);
    const double slopeSnowRetention = evaluateHermiteSmoothStep(
        0.55, 0.69,
        clampedUpwardCosine + windScour + 0.11 * clampedCirque + 0.24 * clampedCouloir * sheerWallCutoff +
            0.11 * clampedBench * (1.0 - 0.55 * clampedButtress) * sheerWallCutoff - 0.14 * clampedButtress);
    const double cirqueBlueIce = clampedCirque *
                                 (1.0 - evaluateHermiteSmoothStep(269.0, 272.2, localTemperatureKelvin)) *
                                 evaluateHermiteSmoothStep(0.84, 0.95, clampedUpwardCosine);
    applyCryosphereSnowIceMantle(
        surface, CryosphereMantleCoverSpecification{
                     .coverWeight = snowClimate * slopeSnowRetention,
                     .compactedIceWeight = static_cast<float>(std::clamp(0.32 * cirqueBlueIce, 0.0, 0.32)),
                     .underlyingBedrockMatterClass = mineralogy.dominantVolumetricBedrockClass,
                 });
    finalizeArchetypeSurfaceMatterSample(surface, localTemperatureKelvin, 0.14f, 0.96f);
    return surface;
}

// Layer 5 projection for glacial cryosphere troughs composing Layer 1 nunatak mineralogy with Layer 4 shared
// cryosphere snow/blue-ice, gravitational moraine debris, and steep rock shedding operators (Warren 1982).
[[nodiscard]] inline ArchetypeSurfaceMatterSample projectGlacialCryosphereSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const GlacialCryospherePointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceExplorer;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;
    const BedrockMineralogyShares mineralogy = extractNormalizedBedrockMineralogy(worldContext, 0.62, 0.34, 0.04);
    const double localTemperatureKelvin = evaluateLapseRateTemperatureKelvin(worldContext, queryElevationMeters, 258.0);
    const MultiScaleSurfaceNoiseSample noise = sampleThreeScaleSurfaceNoise(
        queryWorldPositionMeters, seed, 64.0, 34.0, 18.0, 0x474D415431ULL, 0x534153545231ULL, 0x474D415432ULL);
    const double jointStripe =
        sampleVerticalStreakNoise(queryWorldPositionMeters, 0.22, 26.0, seed ^ 0x4E554E4A4F31ULL);
    const double foliationRib =
        0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * ((queryElevationMeters - baseElevationMeters) / 28.0) +
                             2.2 * noise.coarse);
    const glm::vec3 nunatakBedrockRgb = blendBedrockMineralogyAlbedoLinear(
        mineralogy,
        glm::mix(darkFracturedGneissAlbedoRgb * 0.48f, coolFelsicGraniteAlbedoRgb * 0.64f,
                 static_cast<float>(std::clamp(0.18 + 0.48 * jointStripe + 0.34 * foliationRib, 0.0, 1.0))),
        glm::mix(freshMaficBasaltAlbedoRgb * 0.95f, darkFracturedGneissAlbedoRgb * 0.62f,
                 static_cast<float>(std::clamp(0.15 + 0.55 * jointStripe + 0.30 * noise.fine, 0.0, 1.0))),
        glm::mix(weatheredKarstLimestoneAlbedoRgb * 0.55f, darkFracturedGneissAlbedoRgb * 0.78f,
                 static_cast<float>(0.35 + 0.45 * noise.fine)),
        static_cast<float>(0.64 + 0.36 * evaluateHermiteSmoothStep(0.32, 0.78, clampedUpwardCosine)));

    const double crevasseSteepness = 1.0 - evaluateHermiteSmoothStep(0.68, 0.91, clampedUpwardCosine);
    const double crevasseBlue = std::clamp(
        std::max({evaluateHermiteSmoothStep(0.08, 0.50, pointSample.crevasseDepthFraction),
                  0.92 * crevasseSteepness * evaluateHermiteSmoothStep(0.04, 0.28, pointSample.crevasseDepthFraction),
                  0.82 * pointSample.crevasseRimWeight}),
        0.0, 1.0);
    const double ablationBlue =
        std::clamp(std::max(0.72 * pointSample.ogiveBlueIceFraction * (0.68 + 0.32 * noise.coarse),
                            0.22 * pointSample.tongueIceMask * (0.45 + 0.55 * noise.coarse)),
                   0.0, 0.78);
    const double blueIceExposure = std::clamp(std::max(crevasseBlue, ablationBlue), 0.0, 1.0);
    const float sapphireDepth = static_cast<float>(std::clamp(
        evaluateHermiteSmoothStep(0.14, 0.74, pointSample.crevasseDepthFraction) * (0.58 + 0.42 * crevasseSteepness),
        0.0, 1.0));
    const glm::vec3 turquoiseRim = glm::mix(
        compactedGlacialBlueIceAlbedoRgb, glm::vec3{0.24f, 0.57f, 0.75f},
        static_cast<float>(0.40 + 0.60 * std::max(pointSample.crevasseRimWeight, pointSample.ogiveBlueIceFraction)));

    ArchetypeSurfaceMatterSample surface{
        .stratigraphicBandPhase = static_cast<float>(std::clamp(0.5 + 0.5 * (noise.coarse - 0.5), 0.0, 1.0)),
    };
    applyCryosphereSnowIceMantle(
        surface, CryosphereMantleCoverSpecification{
                     .coverWeight = 1.0,
                     .snowAlbedoLinear = sanitizeLinearAlbedoRgb(alpineFineSnowpackAlbedoRgb *
                                                                 static_cast<float>(0.95 + 0.07 * noise.medium)),
                     .compactedIceAlbedoLinear = glm::mix(turquoiseRim, glm::vec3{0.068f, 0.29f, 0.64f}, sapphireDepth),
                     .compactedIceWeight = static_cast<float>(blueIceExposure),
                     .snowRoughness = 0.54f,
                     .compactedIceRoughness = 0.21f,
                     .classOverrideThreshold = 0.0,
                     .compactedIceSecondaryThreshold = -1.0f,
                     .allowPrimaryIceClass = true,
                     .primaryIceClassThreshold = 0.38f,
                     .underlyingBedrockMatterClass = mineralogy.dominantVolumetricBedrockClass,
                 });
    if (blueIceExposure <= 0.38) {
        surface.secondaryMatterBlend = static_cast<float>(std::max(0.08, blueIceExposure));
    }

    const double moraineCover = evaluateHermiteSmoothStep(
        0.14, 0.52,
        std::max(pointSample.medialMoraineWeight, pointSample.lateralMoraineWeight) + 0.08 * (noise.fine - 0.5));
    const glm::vec3 moraineRgb =
        glm::mix(glm::mix(glacialMoraineFlourAlbedoRgb * 0.38f, darkFracturedGneissAlbedoRgb * 0.62f, 0.52f),
                 nunatakBedrockRgb * 1.10f, 0.38f) *
        static_cast<float>(0.84 + 0.30 * noise.fine);
    overlayGravitationalDebris(surface, moraineCover, moraineRgb, 0.90f, mineralogy.dominantVolumetricBedrockClass, 1.0,
                               0.40, true, true, static_cast<float>(0.25 + 0.35 * (1.0 - moraineCover)), true);

    const double nunatakShed =
        1.0 - evaluateHermiteSmoothStep(
                  0.60, 0.78, clampedUpwardCosine + 0.045 * (noise.medium - 0.5) + 0.14 * pointSample.couloirSnowMask);
    const double trimlineShed =
        1.0 - evaluateHermiteSmoothStep(0.68, 0.85, clampedUpwardCosine + 0.04 * (noise.medium - 0.5));
    const double rockExposure =
        std::clamp(std::max(evaluateHermiteSmoothStep(0.12, 0.72, pointSample.nunatakExposure) * nunatakShed,
                            0.95 * pointSample.wallRockTrimlineMask * trimlineShed),
                   0.0, 1.0);
    applySteepSlopeRockExposureOverlay(surface, rockExposure, nunatakBedrockRgb, 0.82f,
                                       mineralogy.dominantVolumetricBedrockClass, surfaceMatterClassSnowFirn, 0.45,
                                       true);
    finalizeArchetypeSurfaceMatterSample(surface, localTemperatureKelvin, 0.16f, 0.96f);
    return surface;
}

} // namespace derivean::engine::terrainArchetypes::detail
