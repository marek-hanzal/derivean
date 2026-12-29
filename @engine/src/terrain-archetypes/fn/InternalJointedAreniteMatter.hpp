#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteDetail.hpp"
#include "terrain-archetypes/fn/InternalJointedAreniteField.hpp"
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

struct JointedAreniteMatterResult {
    glm::vec3 linearAlbedoRgb = surfaceExplorer::buffQuartzSandstoneAlbedoRgb * 0.68f;
    float roughness = 0.87f;
    float temperatureKelvin = 288.0f;
    float wetnessFraction = 0.0f;
    float bareBedrockExposure = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSandstoneSedimentary;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSandAeolian;
    float secondaryMatterBlend = 0.15f;
};

// Shared Band A (true 3D normal) and Band B/C (macro normal) quartz-arenite pillar field optical & material model
// (Kokaly et al. 2017 USGS Spectral Library v7 quartz sandstone, ferruginous limonite/goethite ledges, quartz sand;
// Bonan 2008 temperate woodland moss groundcover; docs/credits.md).
[[nodiscard]] inline JointedAreniteMatterResult evaluateJointedAreniteSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const JointedArenitePointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double baseTemperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;

    const double chasmFloorElevationMeters = baseElevationMeters + pointSample.chasmFloorElevationOffsetMeters;
    const double heightAboveFloorMeters = std::max(0.0, queryElevationMeters - chasmFloorElevationMeters);
    const double canonicalFloorHeightMeters = std::min(heightAboveFloorMeters, pointSample.heightAboveChasmFloorMeters);
    const double beddingMeters =
        heightAboveFloorMeters + evaluateJointedAreniteBeddingOffsetMeters(queryWorldPositionMeters, seed);
    const double strataWave =
        evaluateJointedAreniteIronstoneStrataWave(heightAboveFloorMeters, queryWorldPositionMeters, seed);

    const double macroSurfaceNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 46.0, seed ^ 0x41524D415431ULL);
    const double mediumGrainNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 10.5, seed ^ 0x41524D415432ULL);
    const double fineSandGrainNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 3.6, seed ^ 0x41524D415433ULL);
    const double fineBedLamina = 0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * (beddingMeters / 3.4));
    const double beddingPartingSeam = std::pow(1.0 - std::abs(std::sin(std::numbers::pi * (beddingMeters / 5.75))), 5.0);

    // 1. Rich linear-sRGB golden-buff Bohemian quartz sandstone modulated across horizontal beds & per-tower tone.
    const glm::vec3 goldenSandstoneRgb = buffQuartzSandstoneAlbedoRgb * 0.70f;
    const glm::vec3 warmHoneyOchreRgb = glm::mix(goldenSandstoneRgb, aridSandstoneOchreAlbedoRgb * 0.80f, 0.44f);
    const glm::vec3 weatheredAshSandstoneRgb{0.30f, 0.285f, 0.252f};
    const float warmToneWeight =
        static_cast<float>(std::clamp(0.48 + 0.34 * pointSample.towerToneSeed + 0.18 * fineBedLamina, 0.0, 1.0));
    glm::vec3 sandstoneShaftRgb = glm::mix(weatheredAshSandstoneRgb, goldenSandstoneRgb, warmToneWeight);
    sandstoneShaftRgb = glm::mix(sandstoneShaftRgb, warmHoneyOchreRgb,
                                 static_cast<float>(0.32 * evaluateHermiteSmoothStep(0.45, 0.90, fineBedLamina)));

    // 2. Subtle natural earthy weathered ochre-rust ferruginous ironstone ledges + crisp horizontal bedding seams.
    constexpr glm::vec3 earthyOchreIronstoneRgb{0.245f, 0.148f, 0.092f};
    const double ironstoneBandMask = evaluateHermiteSmoothStep(0.28, 0.78, strataWave) *
                                     evaluateHermiteSmoothStep(6.5, 13.5, heightAboveFloorMeters);
    glm::vec3 rockAlbedoRgb =
        glm::mix(sandstoneShaftRgb, earthyOchreIronstoneRgb, static_cast<float>(0.68 * ironstoneBandMask));
    float rockRoughness = std::lerp(0.88f, 0.80f, static_cast<float>(ironstoneBandMask));

    // Dark recessed parting seams & shadowed alcoves directly beneath protruding ledges -> stacked stone block feel!
    const double alcoveRecessMask = evaluateHermiteSmoothStep(0.22, 0.78, -strataWave) *
                                    evaluateHermiteSmoothStep(6.5, 13.5, heightAboveFloorMeters);
    const double seamDarkening = std::clamp(
        0.34 * beddingPartingSeam * evaluateHermiteSmoothStep(6.0, 14.0, heightAboveFloorMeters) +
            0.24 * alcoveRecessMask,
        0.0, 0.48);
    rockAlbedoRgb *= static_cast<float>(1.0 - seamDarkening);

    // 3. Signature vertical rainwater / manganese-oxide dark patina streaks descending sheer upper & mid shafts.
    const double broadRunoffNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(
                        {queryWorldPositionMeters.coordinateX, queryWorldPositionMeters.coordinateY * 0.08,
                         queryWorldPositionMeters.coordinateZ},
                        11.0, seed ^ 0x5241494E535431ULL);
    const double fineRunoffNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(
                        {queryWorldPositionMeters.coordinateX, queryWorldPositionMeters.coordinateY * 0.06,
                         queryWorldPositionMeters.coordinateZ},
                        4.8, seed ^ 0x5241494E535432ULL);
    const double steepWallMask = 1.0 - evaluateHermiteSmoothStep(0.42, 0.78, clampedUpwardCosine);
    const double rainwaterStreakWeight =
        steepWallMask * evaluateHermiteSmoothStep(10.0, 34.0, heightAboveFloorMeters) *
        evaluateHermiteSmoothStep(0.50, 0.84,
                                  0.45 * broadRunoffNoise + 0.35 * fineRunoffNoise + 0.20 * pointSample.fluteStreakPhase);
    constexpr glm::vec3 weatheredCharcoalPatinaRgb{0.088f, 0.084f, 0.078f};
    rockAlbedoRgb = glm::mix(rockAlbedoRgb, weatheredCharcoalPatinaRgb, static_cast<float>(0.72 * rainwaterStreakWeight));

    // 4. Sun-bleached weathered sandstone shoulders & pale golden-grey flat tower crowns.
    constexpr glm::vec3 bleachedCrownSandstoneRgb{0.34f, 0.32f, 0.27f};
    const double crownRockMask = evaluateHermiteSmoothStep(0.76, 0.94, clampedUpwardCosine) *
                                 evaluateHermiteSmoothStep(24.0, 48.0, heightAboveFloorMeters);
    rockAlbedoRgb = glm::mix(rockAlbedoRgb, bleachedCrownSandstoneRgb, static_cast<float>(0.55 * crownRockMask));

    glm::vec3 surfaceAlbedoRgb =
        rockAlbedoRgb * static_cast<float>(0.86 + 0.16 * mediumGrainNoise + 0.10 * fineSandGrainNoise);
    float surfaceRoughness = rockRoughness, wetnessFraction = 0.0f;
    std::uint8_t primaryClass = volumetricMatterSandstoneSedimentary;
    std::uint8_t secondaryClass = volumetricMatterSandAeolian;
    float secondaryBlend = static_cast<float>(std::clamp(0.14 + 0.24 * ironstoneBandMask, 0.0, 1.0));

    // 5. Data-driven chasm-floor & valley groundcover: lush dark emerald moss/woodland floor when vegetated;
    //    clean warm desert quartz sand on barren worlds (zero green moss when vegetationCarbon == 0!).
    const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    const double vegetationCoverFraction = evaluateHermiteSmoothStep(0.03, 0.24, vegetationCarbon);
    const double gentleFloorMask = evaluateHermiteSmoothStep(0.70, 0.90, clampedUpwardCosine);
    const double chasmFloorZone = 1.0 - evaluateHermiteSmoothStep(2.5, 9.5, canonicalFloorHeightMeters);
    const double floorCoverWeight = std::clamp(gentleFloorMask * chasmFloorZone, 0.0, 1.0);
    const double talusCoverWeight =
        std::clamp(pointSample.talusApronMask * evaluateHermiteSmoothStep(0.44, 0.80, clampedUpwardCosine) *
                       (1.0 - floorCoverWeight),
                   0.0, 1.0);

    const glm::vec3 quartzSandFloorRgb =
        quartzArkosicSandAlbedoRgb * static_cast<float>(0.72 + 0.16 * mediumGrainNoise);
    const glm::vec3 emeraldMossFloorRgb =
        glm::mix(glm::mix(temperateWoodlandCanopyAlbedoRgb * 1.15f, humidMeadowGrassAlbedoRgb * 0.78f,
                          static_cast<float>(0.35 + 0.45 * macroSurfaceNoise)),
                 organicHumusSoilAlbedoRgb * 0.95f, static_cast<float>(0.18 + 0.26 * (1.0 - fineSandGrainNoise)));
    const glm::vec3 chasmFloorRgb =
        glm::mix(quartzSandFloorRgb, emeraldMossFloorRgb, static_cast<float>(vegetationCoverFraction));
    if (floorCoverWeight > 1.0e-3) {
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, chasmFloorRgb, static_cast<float>(floorCoverWeight));
        surfaceRoughness = std::lerp(surfaceRoughness,
                                     std::lerp(quartzArkosicSandRoughness, vegetationGroundcoverRoughness,
                                               static_cast<float>(vegetationCoverFraction)),
                                     static_cast<float>(floorCoverWeight));
        wetnessFraction = static_cast<float>(0.16 * vegetationCoverFraction * floorCoverWeight);
        if (floorCoverWeight > 0.45) {
            primaryClass = vegetationCoverFraction > 0.45 ? volumetricMatterOrganicTurfMoss : volumetricMatterSandAeolian;
            secondaryClass =
                vegetationCoverFraction > 0.45 ? volumetricMatterSoilClayLoam : volumetricMatterTalusScree;
            secondaryBlend = 0.30f;
        }
    }

    if (talusCoverWeight > 1.0e-3) {
        const glm::vec3 talusRgb =
            glm::mix(glm::mix(goldenSandstoneRgb * 0.85f, quartzSandFloorRgb, 0.40f), emeraldMossFloorRgb,
                     static_cast<float>(0.62 * vegetationCoverFraction));
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, talusRgb, static_cast<float>(0.84 * talusCoverWeight));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.90f, static_cast<float>(talusCoverWeight));
        if (talusCoverWeight > 0.45 && floorCoverWeight <= 0.45) {
            primaryClass = volumetricMatterTalusScree;
            secondaryClass = volumetricMatterSandstoneSedimentary;
            secondaryBlend = 0.35f;
        }
    }

    // Patchy emerald pine-moss & heather caps on flat weathered sandstone crowns (leaving sunlit rock edges exposed!).
    const double crownMossPatch = evaluateHermiteSmoothStep(0.32, 0.72, 0.60 * macroSurfaceNoise + 0.40 * mediumGrainNoise);
    const double summitMossMask = vegetationCoverFraction * pointSample.pillarSummitMask * crownMossPatch *
                                  evaluateHermiteSmoothStep(0.92, 0.985, clampedUpwardCosine) *
                                  evaluateHermiteSmoothStep(28.0, 52.0, heightAboveFloorMeters);
    if (summitMossMask > 1.0e-3) {
        const glm::vec3 summitPineMossRgb =
            glm::mix(borealConiferCanopyAlbedoRgb * 1.35f, tundraMossLichenAlbedoRgb * 0.72f,
                     static_cast<float>(0.35 + 0.45 * macroSurfaceNoise));
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, summitPineMossRgb, static_cast<float>(0.78 * summitMossMask));
        surfaceRoughness = std::lerp(surfaceRoughness, vegetationGroundcoverRoughness, static_cast<float>(summitMossMask));
        if (summitMossMask > 0.55) {
            primaryClass = volumetricMatterOrganicTurfMoss;
            secondaryClass = volumetricMatterSandstoneSedimentary;
            secondaryBlend = static_cast<float>(1.0 - 0.75 * summitMossMask);
        }
    }

    const double localTemperatureKelvin =
        baseTemperatureKelvin - 0.0065 * (queryElevationMeters - baseElevationMeters);
    return JointedAreniteMatterResult{
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(surfaceAlbedoRgb),
        .roughness = std::clamp(surfaceRoughness, 0.68f, 0.96f),
        .temperatureKelvin = static_cast<float>(std::max(localTemperatureKelvin, 50.0)),
        .wetnessFraction = std::clamp(wetnessFraction, 0.0f, 0.30f),
        .bareBedrockExposure = 0.0f,
        .stratigraphicBandPhase = static_cast<float>(std::clamp(0.5 + 0.42 * strataWave, 0.0, 1.0)),
        .primaryMatterClass = primaryClass,
        .secondaryMatterClass = secondaryClass,
        .secondaryMatterBlend = std::clamp(secondaryBlend, 0.0f, 1.0f),
    };
}

[[nodiscard]] inline LocalFeatureArchetypeResult evaluateJointedArenitePillarFieldArchetype(
    const core::Vector3Double& queryPositionMeters, double queryElevationMeters,
    const WorldArchetypeContext& worldContext, double clampedDetailBudget,
    double horizontalFilterWidthMeters = 0.25) noexcept {
    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const JointedAreniteMacroSample macroSample =
        evaluateJointedAreniteMacroSample(queryPositionMeters, worldContext, horizontalFilterWidthMeters);
    const double sculptedElevationMeters = baseElevationMeters + macroSample.reliefMeters * clampedDetailBudget;
    const JointedArenitePointSample pointSample{
        .reliefMeters = macroSample.reliefMeters,
        .chasmFloorElevationOffsetMeters = macroSample.chasmFloorElevationOffsetMeters,
        .heightAboveChasmFloorMeters = macroSample.heightAboveChasmFloorMeters,
        .massifClusterMask = macroSample.massifClusterMask, .pillarWallMask = macroSample.pillarWallMask,
        .pillarSummitMask = macroSample.pillarSummitMask, .talusApronMask = macroSample.talusApronMask,
        .fluteStreakPhase = macroSample.fluteStreakPhase, .towerToneSeed = macroSample.towerToneSeed,
    };
    const JointedAreniteMatterResult surfaceMatter = evaluateJointedAreniteSurfaceMatter(
        queryPositionMeters, sculptedElevationMeters, macroSample.macroUpwardNormalCosine, pointSample, worldContext);
    const double threeDimensionalNyquist =
        evaluateWavelengthNyquistWeight(26.0, sanitizeNonNegativeDouble(horizontalFilterWidthMeters));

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
        .bareBedrockExposure = surfaceMatter.bareBedrockExposure,
        .threeDimensionalDetailAmplitudeMeters = static_cast<float>(2.4 * threeDimensionalNyquist * clampedDetailBudget),
        .isFallbackGrey = false,
    };
    return result;
}

} // namespace derivean::engine::terrainArchetypes::detail
