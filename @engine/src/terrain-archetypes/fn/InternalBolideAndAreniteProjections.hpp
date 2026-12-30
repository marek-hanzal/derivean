#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteDetail.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
#include "terrain-archetypes/fn/InternalMatterOpticalProjection.hpp"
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

// Layer 5 projection for jointed quartz-arenite pillar fields composing Layer 1 bedding substrate with Layer 4 shared
// steep-wall rainwater patina, biosphere chasm/crown moss (with barren quartz sand fallback), and talus aprons.
[[nodiscard]] inline ArchetypeSurfaceMatterSample projectJointedAreniteSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const JointedArenitePointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double localTemperatureKelvin = evaluateLapseRateTemperatureKelvin(worldContext, queryElevationMeters);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;

    const double heightAboveFloorMeters =
        std::max(0.0, queryElevationMeters - (baseElevationMeters + pointSample.chasmFloorElevationOffsetMeters));
    const double canonicalFloorHeightMeters = std::min(heightAboveFloorMeters, pointSample.heightAboveChasmFloorMeters);
    const double beddingMeters =
        heightAboveFloorMeters + evaluateJointedAreniteBeddingOffsetMeters(queryWorldPositionMeters, seed);
    const double strataWave =
        evaluateJointedAreniteIronstoneStrataWave(heightAboveFloorMeters, queryWorldPositionMeters, seed);
    const MultiScaleSurfaceNoiseSample noise = sampleThreeScaleSurfaceNoise(
        queryWorldPositionMeters, seed, 46.0, 10.5, 3.6, 0x41524D415431ULL, 0x41524D415432ULL, 0x41524D415433ULL);
    const double fineBedLamina = 0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * (beddingMeters / 3.4));
    const double partingSeam = std::pow(1.0 - std::abs(std::sin(std::numbers::pi * (beddingMeters / 5.75))), 5.0);

    const glm::vec3 goldenSandstoneRgb = buffQuartzSandstoneAlbedoRgb * 0.70f;
    glm::vec3 shaftRgb = glm::mix(
        glm::vec3{0.30f, 0.285f, 0.252f}, goldenSandstoneRgb,
        static_cast<float>(std::clamp(0.48 + 0.34 * pointSample.towerToneSeed + 0.18 * fineBedLamina, 0.0, 1.0)));
    shaftRgb = glm::mix(shaftRgb, glm::mix(goldenSandstoneRgb, aridSandstoneOchreAlbedoRgb * 0.80f, 0.44f),
                        static_cast<float>(0.32 * evaluateHermiteSmoothStep(0.45, 0.90, fineBedLamina)));
    const double shaftFloorGate = evaluateHermiteSmoothStep(6.5, 13.5, heightAboveFloorMeters);
    const double ironstoneBandMask = evaluateHermiteSmoothStep(0.28, 0.78, strataWave) * shaftFloorGate;
    const double seamDarkening =
        std::clamp(0.34 * partingSeam * evaluateHermiteSmoothStep(6.0, 14.0, heightAboveFloorMeters) +
                       0.24 * evaluateHermiteSmoothStep(0.22, 0.78, -strataWave) * shaftFloorGate,
                   0.0, 0.48);

    ArchetypeSurfaceMatterSample surface{
        .linearAlbedoRgb =
            glm::mix(shaftRgb, glm::vec3{0.245f, 0.148f, 0.092f}, static_cast<float>(0.68 * ironstoneBandMask)) *
            static_cast<float>(1.0 - seamDarkening),
        .roughness = std::lerp(0.88f, 0.80f, static_cast<float>(ironstoneBandMask)),
        .stratigraphicBandPhase = static_cast<float>(std::clamp(0.5 + 0.42 * strataWave, 0.0, 1.0)),
        .primaryMatterClass = volumetricMatterSandstoneSedimentary,
        .secondaryMatterClass = volumetricMatterSandAeolian,
        .secondaryMatterBlend = static_cast<float>(std::clamp(0.14 + 0.24 * ironstoneBandMask, 0.0, 1.0)),
    };

    const double broadRunoff =
        sampleVerticalStreakNoise(queryWorldPositionMeters, 0.08, 11.0, seed ^ 0x5241494E535431ULL);
    const double fineRunoff =
        sampleVerticalStreakNoise(queryWorldPositionMeters, 0.06, 4.8, seed ^ 0x5241494E535432ULL);
    applySteepWallWeatheringOverlay(
        surface, SteepWallWeatheringSpecification{
                     .upwardNormalCosine = clampedUpwardCosine,
                     .steepSlopeLowerCosine = 0.42,
                     .steepSlopeUpperCosine = 0.78,
                     .verticalZoneGate = evaluateHermiteSmoothStep(10.0, 34.0, heightAboveFloorMeters),
                     .patinaIntensity = evaluateHermiteSmoothStep(
                         0.50, 0.84, 0.45 * broadRunoff + 0.35 * fineRunoff + 0.20 * pointSample.fluteStreakPhase),
                     .patinaAlbedoLinear = glm::vec3{0.088f, 0.084f, 0.078f},
                 });
    const double crownRockMask = evaluateHermiteSmoothStep(0.76, 0.94, clampedUpwardCosine) *
                                 evaluateHermiteSmoothStep(24.0, 48.0, heightAboveFloorMeters);
    surface.linearAlbedoRgb =
        glm::mix(surface.linearAlbedoRgb, glm::vec3{0.34f, 0.32f, 0.27f}, static_cast<float>(0.55 * crownRockMask)) *
        static_cast<float>(0.86 + 0.16 * noise.medium + 0.10 * noise.fine);

    const double vegetationCover = evaluateBiosphereSupplyFraction(worldContext, 0.03, 0.24);
    const double floorCoverWeight =
        std::clamp(evaluateHermiteSmoothStep(0.70, 0.90, clampedUpwardCosine) *
                       (1.0 - evaluateHermiteSmoothStep(2.5, 9.5, canonicalFloorHeightMeters)),
                   0.0, 1.0);
    const double talusCoverWeight =
        std::clamp(pointSample.talusApronMask * evaluateHermiteSmoothStep(0.44, 0.80, clampedUpwardCosine) *
                       (1.0 - floorCoverWeight),
                   0.0, 1.0);
    const glm::vec3 quartzSandFloorRgb = quartzArkosicSandAlbedoRgb * static_cast<float>(0.72 + 0.16 * noise.medium);
    const glm::vec3 emeraldMossFloorRgb =
        glm::mix(glm::mix(temperateWoodlandCanopyAlbedoRgb * 1.15f, humidMeadowGrassAlbedoRgb * 0.78f,
                          static_cast<float>(0.35 + 0.45 * noise.coarse)),
                 organicHumusSoilAlbedoRgb * 0.95f, static_cast<float>(0.18 + 0.26 * (1.0 - noise.fine)));

    applyBiosphereGroundcoverMantle(surface, BiosphereMantleCoverSpecification{
                                                 .coverWeight = floorCoverWeight,
                                                 .vegetationSupplyFraction = vegetationCover,
                                                 .useBarrenFallbackBlend = true,
                                                 .vegetatedAlbedoLinear = emeraldMossFloorRgb,
                                                 .barrenFallbackAlbedoLinear = quartzSandFloorRgb,
                                                 .barrenFallbackRoughness = quartzArkosicSandRoughness,
                                                 .wetnessContribution = 0.16f,
                                                 .assignWetnessDirectly = true,
                                                 .useExplicitSecondaryBlend = true,
                                                 .explicitSecondaryBlend = 0.30f,
                                             });
    overlayGravitationalDebris(surface, talusCoverWeight,
                               glm::mix(glm::mix(goldenSandstoneRgb * 0.85f, quartzSandFloorRgb, 0.40f),
                                        emeraldMossFloorRgb, static_cast<float>(0.62 * vegetationCover)),
                               0.90f, volumetricMatterSandstoneSedimentary, 0.84, 0.45, floorCoverWeight <= 0.45, true,
                               0.35f);

    const double summitMossBase = pointSample.pillarSummitMask *
                                  evaluateHermiteSmoothStep(0.32, 0.72, 0.60 * noise.coarse + 0.40 * noise.medium) *
                                  evaluateHermiteSmoothStep(0.92, 0.985, clampedUpwardCosine) *
                                  evaluateHermiteSmoothStep(28.0, 52.0, heightAboveFloorMeters);
    overlayBiosphereGroundcover(surface, summitMossBase, vegetationCover,
                                glm::mix(borealConiferCanopyAlbedoRgb * 1.35f, tundraMossLichenAlbedoRgb * 0.72f,
                                         static_cast<float>(0.35 + 0.45 * noise.coarse)),
                                vegetationGroundcoverRoughness, volumetricMatterSandstoneSedimentary, 0.78, 0.55, true,
                                true, static_cast<float>(1.0 - 0.75 * vegetationCover * summitMossBase));
    finalizeArchetypeSurfaceMatterSample(surface, localTemperatureKelvin, 0.68f, 0.96f, 0.30f);
    return surface;
}

// Layer 5 projection for bolide impact crater fields composing Layer 1 mineralogy with Layer 4 shared breccia talus,
// steep excavated rim/peak rock exposure, and cold frost operators (Melosh 1989; Kokaly et al. 2017).
[[nodiscard]] inline ArchetypeSurfaceMatterSample projectBolideImpactSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const BolideImpactPointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double localTemperatureKelvin = evaluateLapseRateTemperatureKelvin(worldContext, queryElevationMeters);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const BedrockMineralogyShares mineralogy =
        extractNormalizedBedrockMineralogy(worldContext, 0.43, 0.55, 0.02, volumetricMatterMaficCrystalline);
    const MultiScaleSurfaceNoiseSample noise =
        sampleThreeScaleSurfaceNoise(queryWorldPositionMeters, worldContext.planetSeed, 155.0, 38.0, 11.5,
                                     0x424D415431ULL, 0x424D415432ULL, 0x424D415433ULL);
    const double warpedStrataPhase =
        0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * ((queryElevationMeters - baseElevationMeters) / 68.0) +
                             3.8 * noise.coarse + 1.4 * noise.medium);
    const float bandPhase = static_cast<float>(
        std::clamp(0.16 * warpedStrataPhase + 0.44 * noise.medium + 0.26 * noise.fine + 0.14 * noise.coarse, 0.0, 1.0));

    const glm::vec3 freshBedrockRgb = blendBedrockMineralogyAlbedoLinear(
        mineralogy,
        glm::mix(coolFelsicGraniteAlbedoRgb * 1.02f, alpineLeucograniteAlbedoRgb * 1.28f, 0.28f + 0.65f * bandPhase),
        glm::mix(freshMaficBasaltAlbedoRgb * 1.55f, andesiticTuffAlbedoRgb * 0.80f, 0.25f + 0.65f * bandPhase),
        glm::mix(weatheredKarstLimestoneAlbedoRgb, paleLimestoneChalkAlbedoRgb, 0.35f + 0.55f * bandPhase));
    const glm::vec3 regolithBaseRgb = blendBedrockMineralogyAlbedoLinear(
        mineralogy,
        glm::mix(darkFracturedGneissAlbedoRgb * 1.05f, glacialMoraineFlourAlbedoRgb * 0.74f,
                 static_cast<float>(0.24 + 0.56 * noise.coarse)),
        glm::mix(freshMaficBasaltAlbedoRgb * 1.08f, weatheredMaficRegolithAlbedoRgb * 0.78f,
                 static_cast<float>(0.28 + 0.52 * noise.coarse)),
        glm::mix(weatheredKarstLimestoneAlbedoRgb * 0.72f, paleLimestoneChalkAlbedoRgb * 0.76f,
                 static_cast<float>(0.30 + 0.50 * noise.coarse)));

    const std::uint8_t regolithClass =
        (sanitizeNonNegativeDouble(worldContext.soilThicknessMeters) > 0.35 || mineralogy.normalizedFelsic >= 0.45)
            ? volumetricMatterSoilClayLoam
            : volumetricMatterSandAeolian;
    const double steepExposure = 1.0 - evaluateHermiteSmoothStep(0.68, 0.90, clampedUpwardCosine);
    const double bedrockMask =
        std::clamp(std::max({steepExposure, 0.88 * pointSample.rimScarpMask, 0.92 * pointSample.centralUpliftMask,
                             0.68 * pointSample.radialRidgeCrestMask * (0.45 + 0.55 * steepExposure)}) *
                       (1.0 - 0.82 * pointSample.craterFloorMask),
                   0.0, 1.0);
    const double talusMask = std::clamp((0.85 * pointSample.slumpChuteTalusMask + 0.55 * pointSample.terraceBenchMask) *
                                            evaluateHermiteSmoothStep(0.62, 0.84, clampedUpwardCosine) *
                                            (1.0 - 0.45 * evaluateHermiteSmoothStep(0.94, 0.995, clampedUpwardCosine)) *
                                            (1.0 - 0.55 * bedrockMask),
                                        0.0, 1.0);

    ArchetypeSurfaceMatterSample surface{
        .linearAlbedoRgb =
            glm::mix(regolithBaseRgb * static_cast<float>(1.0 - 0.22 * pointSample.craterFloorMask),
                     sanitizeLinearAlbedoRgb(freshBedrockRgb * 1.24f),
                     static_cast<float>(0.42 * pointSample.freshEjectaRayMask * (0.55 + 0.45 * noise.fine))),
        .roughness = 0.93f,
        .stratigraphicBandPhase = bandPhase,
        .primaryMatterClass = regolithClass,
        .secondaryMatterClass = volumetricMatterTalusScree,
        .secondaryMatterBlend = static_cast<float>(std::clamp(talusMask + 0.35 * bedrockMask, 0.0, 1.0)),
    };
    overlayGravitationalDebris(surface, talusMask,
                               sanitizeLinearAlbedoRgb(glm::mix(regolithBaseRgb * 0.96f, freshBedrockRgb * 1.06f,
                                                                static_cast<float>(0.35 + 0.40 * noise.medium))),
                               0.88f, bedrockMask > 0.20 ? mineralogy.dominantVolumetricBedrockClass : regolithClass,
                               1.0, 0.38, bedrockMask < 0.48);
    applySteepSlopeRockExposureOverlay(surface, bedrockMask, freshBedrockRgb * (1.06f + 0.14f * bandPhase), 0.80f,
                                       mineralogy.dominantVolumetricBedrockClass,
                                       talusMask > 0.25 ? volumetricMatterTalusScree : regolithClass, 0.48, false);
    surface.linearAlbedoRgb *= static_cast<float>(0.88 + 0.14 * noise.medium + 0.10 * noise.fine);

    const double frostSupply = evaluateCryosphereClimateSupply(worldContext, localTemperatureKelvin, 266.0, 273.0, 10.0,
                                                               120.0, 0.05, 0.35, false);
    applyCryosphereSnowIceMantle(
        surface, CryosphereMantleCoverSpecification{
                     .coverWeight = frostSupply * evaluateHermiteSmoothStep(0.76, 0.92, clampedUpwardCosine),
                     .classOverrideThreshold = 0.50,
                     .underlyingBedrockMatterClass = mineralogy.dominantVolumetricBedrockClass,
                 });
    finalizeArchetypeSurfaceMatterSample(surface, localTemperatureKelvin, 0.45f, 0.96f);
    return surface;
}

} // namespace derivean::engine::terrainArchetypes::detail
