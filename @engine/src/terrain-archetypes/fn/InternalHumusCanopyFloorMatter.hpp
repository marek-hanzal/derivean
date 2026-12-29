#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorDetail.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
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

struct HumusCanopyFloorMatterResult {
    glm::vec3 linearAlbedoRgb{0.072f, 0.132f, 0.044f};
    float roughness = 0.91f;
    float temperatureKelvin = 286.0f;
    float wetnessFraction = 0.0f;
    float bareBedrockExposure = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;
    float secondaryMatterBlend = 0.30f;
};

// Shared Band A (true 3D normal) and Band B/C (macro normal) temperate humus-floor optical & soil-horizon model
// (Schaetzl et al. 1989; Ulanova 2000; Kokaly et al. 2017 USGS Spectral Library v7; Bonan 2008; docs/credits.md).
[[nodiscard]] inline HumusCanopyFloorMatterResult evaluateHumusCanopyFloorSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const HumusCanopyFloorPointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double localTemperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin) -
        0.0065 * (queryElevationMeters - baseElevationMeters);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double radialUnitDirection = sanitizeUnitDirectionVector(
        core::finitePosition(queryWorldPositionMeters) && core::computeVectorLength(queryWorldPositionMeters) > 1.0
            ? queryWorldPositionMeters
            : worldContext.unitDirection);

    const double macroPatchNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 76.0, seed ^ 0x48554D4D31ULL);
    const double mesoPatchNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 15.0, seed ^ 0x48554D4D32ULL);
    const double finePatchNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 5.8, seed ^ 0x48554D4D33ULL);
    const double microTuftNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 2.5, seed ^ 0x48554D4D34ULL);
    const double rillWave = evaluateHumusCanopyFloorBankRillWave(queryWorldPositionMeters, radialUnitDirection, seed);
    const double subBorealWeight = 1.0 - evaluateHermiteSmoothStep(274.0, 281.0, localTemperatureKelvin);
    const double aridityShift =
        evaluateHermiteSmoothStep(1.10, 1.80, sanitizeFiniteDouble(worldContext.budykoAridityIndex, 0.85));

    // 1. Multi-scale mottled organic forest-floor mosaic (2.5 m, 6 m, 15 m, 76 m) with north/south aspect shading.
    const glm::vec3 coolNorthMossRgb = glm::mix(glm::vec3{0.036f, 0.106f, 0.044f}, glm::vec3{0.062f, 0.142f, 0.048f},
                                                static_cast<float>(0.25 + 0.55 * finePatchNoise));
    const glm::vec3 warmSouthMossRgb = glm::mix(glm::vec3{0.072f, 0.148f, 0.042f}, glm::vec3{0.122f, 0.172f, 0.056f},
                                                static_cast<float>(0.25 + 0.55 * macroPatchNoise));
    const glm::vec3 baseMossAlbedoRgb =
        glm::mix(warmSouthMossRgb, coolNorthMossRgb, static_cast<float>(pointSample.aspectCoolnessMask));
    const glm::vec3 bryophyteCushionRgb =
        glm::mix(glm::mix(glm::vec3{0.098f, 0.192f, 0.052f}, glm::vec3{0.152f, 0.188f, 0.082f},
                          static_cast<float>(0.25 + 0.55 * microTuftNoise)),
                 tundraMossLichenAlbedoRgb * 0.92f, static_cast<float>(0.74 * subBorealWeight));
    const glm::vec3 espressoHumusRgb = organicHumusSoilAlbedoRgb * 0.72f;
    const glm::vec3 temperateLitterDuffRgb =
        glm::mix(espressoHumusRgb, glm::vec3{0.238f, 0.128f, 0.056f},
                 static_cast<float>(0.36 + 0.54 * evaluateHermiteSmoothStep(
                                                      0.22, 0.78, 0.55 * finePatchNoise + 0.45 * microTuftNoise)));
    const glm::vec3 litterDuffAlbedoRgb = glm::mix(temperateLitterDuffRgb,
                                                   glm::mix(espressoHumusRgb, borealConiferCanopyAlbedoRgb * 1.42f,
                                                            static_cast<float>(0.45 + 0.35 * mesoPatchNoise)),
                                                   static_cast<float>(subBorealWeight));
    const glm::vec3 sunlitClearingRgb = glm::mix(glm::vec3{0.112f, 0.165f, 0.050f}, glm::vec3{0.192f, 0.164f, 0.068f},
                                                 static_cast<float>(0.35 + 0.32 * aridityShift));

    const double clearingWeight = std::clamp(
        pointSample.ridgeHeightFactor * (1.0 - 0.55 * pointSample.aspectCoolnessMask) * (0.52 + 0.40 * aridityShift) *
            evaluateHermiteSmoothStep(0.32, 0.76, 0.58 * macroPatchNoise + 0.42 * mesoPatchNoise) *
            (1.0 - 0.75 * pointSample.cradlePitMask),
        0.0, 1.0);
    const double tuftMossWeight =
        std::clamp(0.88 * pointSample.moundKnollMask * (0.68 + 0.32 * microTuftNoise) +
                       0.36 * evaluateHermiteSmoothStep(0.35, 0.78, 0.55 * finePatchNoise + 0.45 * microTuftNoise) *
                           (1.0 - pointSample.cradlePitMask),
                   0.0, 0.95);
    const double baseLitterWeight =
        std::clamp(0.34 * evaluateHermiteSmoothStep(0.28, 0.72, 0.52 * macroPatchNoise + 0.48 * mesoPatchNoise) *
                           (1.0 - 0.62 * pointSample.moundKnollMask) * (1.0 - 0.35 * pointSample.ridgeHeightFactor) +
                       0.88 * pointSample.cradlePitMask +
                       0.24 * pointSample.swaleMoistureMask * (1.0 - pointSample.moundKnollMask),
                   0.0, 0.94);

    glm::vec3 surfaceAlbedoRgb = glm::mix(baseMossAlbedoRgb, sunlitClearingRgb, static_cast<float>(clearingWeight));
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, bryophyteCushionRgb, static_cast<float>(tuftMossWeight));
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, litterDuffAlbedoRgb, static_cast<float>(baseLitterWeight));
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, espressoHumusRgb,
                                static_cast<float>(0.42 * pointSample.cradlePitMask * (1.0 - finePatchNoise)));
    surfaceAlbedoRgb *=
        static_cast<float>(0.84 + 0.16 * mesoPatchNoise + 0.12 * finePatchNoise + 0.08 * microTuftNoise);
    float surfaceRoughness =
        std::lerp(0.94f, 0.88f, static_cast<float>(0.65 * baseLitterWeight + 0.35 * microTuftNoise));
    float wetnessFraction = 0.0f;
    std::uint8_t primaryClass =
        baseLitterWeight > 0.54 ? volumetricMatterSoilClayLoam : volumetricMatterOrganicTurfMoss;
    std::uint8_t secondaryClass =
        baseLitterWeight > 0.54 ? volumetricMatterOrganicTurfMoss : volumetricMatterSoilClayLoam;
    float secondaryBlend = static_cast<float>(std::clamp(0.26 + 0.35 * baseLitterWeight, 0.0, 1.0));

    // Exposed B-horizon mineral soil slumps on steep pit-facing mound faces & occasional moss-draped slope boulders.
    constexpr glm::vec3 illuvialSubsoilOchreRgb{0.235f, 0.142f, 0.078f};
    const double moundSlumpExposure =
        std::clamp(pointSample.moundSlumpMask * evaluateHermiteSmoothStep(0.28, 0.70, finePatchNoise), 0.0, 1.0);
    if (moundSlumpExposure > 1.0e-3) {
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb,
                                    glm::mix(humidAlluvialLoamAlbedoRgb * 0.72f, illuvialSubsoilOchreRgb,
                                             static_cast<float>(0.50 + 0.40 * microTuftNoise)),
                                    static_cast<float>(0.80 * moundSlumpExposure));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.86f, static_cast<float>(moundSlumpExposure));
    }
    const double carbonateShare = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const glm::vec3 weatheredParentRockRgb =
        glm::mix(coolFelsicGraniteAlbedoRgb * 0.62f, weatheredKarstLimestoneAlbedoRgb * 0.56f,
                 static_cast<float>(carbonateShare));
    const double slopeBoulderExposure =
        (1.0 - evaluateHermiteSmoothStep(0.84, 0.94, clampedUpwardCosine)) * (1.0 - pointSample.gullyBankZoneMask) *
        evaluateHermiteSmoothStep(0.68, 0.84, 0.55 * mesoPatchNoise + 0.45 * finePatchNoise);
    if (slopeBoulderExposure > 1.0e-3) {
        const glm::vec3 mossDrapedBoulderRgb =
            glm::mix(weatheredParentRockRgb, coolNorthMossRgb, static_cast<float>(0.35 * microTuftNoise));
        surfaceAlbedoRgb =
            glm::mix(surfaceAlbedoRgb, mossDrapedBoulderRgb, static_cast<float>(0.82 * slopeBoulderExposure));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.76f, static_cast<float>(slopeBoulderExposure));
    }

    // 2. Stratified soil cut-banks (O -> A -> B -> C horizons) with overhanging moss tongues, rain rills & bank
    // seepage.
    const double cutBankWeight = std::clamp(
        std::max((1.0 - evaluateHermiteSmoothStep(0.75, 0.91, clampedUpwardCosine)) * pointSample.gullyBankZoneMask,
                 0.78 * pointSample.cutBankWallMask),
        0.0, 1.0);
    const double rimElevationMeters = baseElevationMeters + pointSample.gullyRimElevationOffsetMeters;
    const double channelElevationMeters = baseElevationMeters + pointSample.channelFloorElevationOffsetMeters;
    const double depthBelowRimMeters =
        std::max(0.0, rimElevationMeters - queryElevationMeters +
                          evaluateHumusCanopyFloorHorizonUndulationMeters(queryWorldPositionMeters, seed));
    if (cutBankWeight > 1.0e-3) {
        const double mossCurtainTongue =
            (1.0 - evaluateHermiteSmoothStep(0.65, 2.55, depthBelowRimMeters - 0.75 * rillWave)) *
            evaluateHermiteSmoothStep(0.28, 0.72, 0.55 * mesoPatchNoise + 0.45 * finePatchNoise);
        const glm::vec3 horizonORgb = glm::mix(
            organicHumusSoilAlbedoRgb * 0.64f, glm::vec3{0.048f, 0.114f, 0.036f},
            static_cast<float>(std::clamp(0.45 * (1.0 - evaluateHermiteSmoothStep(0.0, 1.1, depthBelowRimMeters)) +
                                              0.65 * mossCurtainTongue,
                                          0.0, 0.88)));
        const glm::vec3 horizonARgb = glm::mix(humidAlluvialLoamAlbedoRgb * 0.55f, humidAlluvialLoamAlbedoRgb * 0.72f,
                                               static_cast<float>(finePatchNoise));
        const double strataBand = 0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * (depthBelowRimMeters / 2.6));
        const glm::vec3 horizonBRgb =
            glm::mix(glm::vec3{0.165f, 0.096f, 0.052f}, illuvialSubsoilOchreRgb,
                     static_cast<float>(std::clamp(0.32 + 0.42 * strataBand + 0.26 * microTuftNoise, 0.0, 1.0)));
        const double blendOToA = evaluateHermiteSmoothStep(1.25, 2.25, depthBelowRimMeters);
        const double blendAToB = evaluateHermiteSmoothStep(3.4, 4.7, depthBelowRimMeters);
        glm::vec3 cutBankAlbedoRgb = glm::mix(glm::mix(horizonORgb, horizonARgb, static_cast<float>(blendOToA)),
                                              horizonBRgb, static_cast<float>(blendAToB));
        const double seepageDarkening =
            1.0 - 0.26 * (1.0 - evaluateHermiteSmoothStep(
                                    0.3, 2.4, std::max(0.0, queryElevationMeters - channelElevationMeters)));
        cutBankAlbedoRgb *= static_cast<float>(seepageDarkening * (0.84 + 0.22 * (0.5 + 0.5 * rillWave)));
        float cutBankRoughness = std::lerp(0.92f, 0.84f, static_cast<float>(blendAToB));

        const double bedrockOutcropMask =
            evaluateHermiteSmoothStep(6.0, 8.6, depthBelowRimMeters) *
            evaluateHermiteSmoothStep(0.40, 0.78, pointSample.outerBendMask) *
            evaluateHermiteSmoothStep(0.45, 0.76, 0.55 * mesoPatchNoise + 0.45 * finePatchNoise);
        cutBankAlbedoRgb = glm::mix(cutBankAlbedoRgb, weatheredParentRockRgb, static_cast<float>(bedrockOutcropMask));
        cutBankRoughness = std::lerp(cutBankRoughness, 0.74f, static_cast<float>(bedrockOutcropMask));

        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, cutBankAlbedoRgb, static_cast<float>(cutBankWeight));
        surfaceRoughness = std::lerp(surfaceRoughness, cutBankRoughness, static_cast<float>(cutBankWeight));
        if (cutBankWeight > 0.45) {
            primaryClass = bedrockOutcropMask > 0.50 ? (carbonateShare > 0.50 ? volumetricMatterCarbonateLimestone
                                                                              : volumetricMatterIgneousGranite)
                                                     : volumetricMatterSoilClayLoam;
            secondaryClass = volumetricMatterOrganicTurfMoss;
            secondaryBlend = static_cast<float>(std::clamp(1.0 - 0.72 * blendOToA, 0.0, 1.0));
        }
    }

    // 3. Narrow damp mossy tributary seepage creeks & mottled wet slate/umber cobble point bars with mossy fringes.
    const double tributaryBedWeight =
        std::clamp(pointSample.tributaryBedMask * (1.0 - pointSample.streamWaterMask), 0.0, 1.0);
    if (tributaryBedWeight > 1.0e-3) {
        const glm::vec3 wetMossyCreekBedRgb = glm::mix(
            glm::vec3{0.052f, 0.112f, 0.058f}, glm::vec3{0.118f, 0.122f, 0.100f}, static_cast<float>(microTuftNoise));
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, wetMossyCreekBedRgb, static_cast<float>(tributaryBedWeight));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.42f, static_cast<float>(tributaryBedWeight));
        wetnessFraction = std::lerp(wetnessFraction, 0.36f, static_cast<float>(tributaryBedWeight));
    }
    const double gravelBarWeight =
        std::clamp(pointSample.gravelBarMask * (1.0 - pointSample.streamWaterMask), 0.0, 1.0);
    if (gravelBarWeight > 1.0e-3) {
        const double cobbleMix = std::clamp(0.45 * finePatchNoise + 0.55 * microTuftNoise, 0.0, 1.0);
        glm::vec3 dampCobbleRgb = glm::mix(glm::vec3{0.108f, 0.114f, 0.120f}, glm::vec3{0.278f, 0.214f, 0.156f},
                                           static_cast<float>(evaluateHermiteSmoothStep(0.18, 0.84, cobbleMix)));
        dampCobbleRgb = glm::mix(
            dampCobbleRgb, coolNorthMossRgb * 1.25f,
            static_cast<float>(0.75 * (1.0 - gravelBarWeight) * evaluateHermiteSmoothStep(0.32, 0.72, finePatchNoise)));
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, dampCobbleRgb, static_cast<float>(gravelBarWeight));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.34f, static_cast<float>(gravelBarWeight));
        wetnessFraction = std::lerp(wetnessFraction, 0.72f, static_cast<float>(gravelBarWeight));
        if (gravelBarWeight > 0.45) {
            primaryClass = volumetricMatterTalusScree;
            secondaryClass = volumetricMatterSoilClayLoam;
            secondaryBlend = 0.30f;
        }
    }

    // 4. Mirror-flat shaded woodland headwater stream surface brightening slightly over shallow pebble riffles.
    const double streamWaterWeight =
        std::clamp(pointSample.streamWaterMask * evaluateHermiteSmoothStep(0.84, 0.96, clampedUpwardCosine), 0.0, 1.0);
    if (streamWaterWeight > 1.0e-3) {
        const glm::vec3 streamAlbedoRgb = glm::mix(
            glm::vec3{0.056f, 0.138f, 0.114f}, glm::vec3{0.122f, 0.166f, 0.122f},
            static_cast<float>(std::clamp(0.60 * pointSample.streamShallowFactor + 0.40 * microTuftNoise, 0.0, 1.0)));
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, streamAlbedoRgb, static_cast<float>(streamWaterWeight));
        surfaceRoughness = std::lerp(surfaceRoughness, 0.07f, static_cast<float>(streamWaterWeight));
        wetnessFraction = std::lerp(wetnessFraction, 1.0f, static_cast<float>(streamWaterWeight));
        if (streamWaterWeight > 0.45) {
            primaryClass = volumetricMatterTalusScree;
            secondaryClass = volumetricMatterSoilClayLoam;
            secondaryBlend = 0.15f;
        }
    }

    return HumusCanopyFloorMatterResult{
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(surfaceAlbedoRgb),
        .roughness = std::clamp(surfaceRoughness, 0.06f, 0.95f),
        .temperatureKelvin = static_cast<float>(std::max(localTemperatureKelvin, 50.0)),
        .wetnessFraction = std::clamp(wetnessFraction, 0.0f, 1.0f),
        .bareBedrockExposure = 0.0f,
        .stratigraphicBandPhase = static_cast<float>(std::clamp(depthBelowRimMeters / 10.0, 0.0, 1.0)),
        .primaryMatterClass = primaryClass,
        .secondaryMatterClass = secondaryClass,
        .secondaryMatterBlend = std::clamp(secondaryBlend, 0.0f, 1.0f),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
