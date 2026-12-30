#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorDetail.hpp"
#include "terrain-archetypes/fn/InternalHumusCanopyFloorField.hpp"
#include "terrain-archetypes/fn/InternalMatterOpticalProjection.hpp"
#include "terrain-archetypes/fn/InternalPlanetaryLandformOperators.hpp"
#include "terrain-archetypes/schema/ArchetypeSurfaceMatterSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Layer 5 projection for humus canopy floors composing multi-scale organic litter/moss mosaic with Layer 4 shared
// stratified O/A/B/C cut-bank soil horizons and wet creek/gravel-bar/stream overlays (Schaetzl et al. 1989).
[[nodiscard]] inline ArchetypeSurfaceMatterSample projectHumusCanopyFloorSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const HumusCanopyFloorPointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double localTemperatureKelvin = evaluateLapseRateTemperatureKelvin(worldContext, queryElevationMeters);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double radialUnitDirection =
        resolveQuerySurfaceUnitDirection(queryWorldPositionMeters, worldContext);
    const MultiScaleSurfaceNoiseSample noise = sampleThreeScaleSurfaceNoise(
        queryWorldPositionMeters, seed, 76.0, 15.0, 5.8, 0x48554D4D31ULL, 0x48554D4D32ULL, 0x48554D4D33ULL);
    const double microTuft =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 2.5, seed ^ 0x48554D4D34ULL);
    const double rillWave = evaluateHumusCanopyFloorBankRillWave(queryWorldPositionMeters, radialUnitDirection, seed);
    const double subBorealWeight = 1.0 - evaluateHermiteSmoothStep(274.0, 281.0, localTemperatureKelvin);
    const double aridityShift =
        evaluateHermiteSmoothStep(1.10, 1.80, sanitizeFiniteDouble(worldContext.budykoAridityIndex, 0.85));

    // Local exception: coupled windthrow pit-and-mound forest-floor humus/moss/duff/clearing micro-mosaic tied directly
    // to cradle/knoll/aspect dipoles (Ulanova 2000).
    const glm::vec3 coolNorthMossRgb = glm::mix(glm::vec3{0.036f, 0.106f, 0.044f}, glm::vec3{0.062f, 0.142f, 0.048f},
                                                static_cast<float>(0.25 + 0.55 * noise.fine));
    const glm::vec3 baseMossRgb =
        glm::mix(glm::mix(glm::vec3{0.072f, 0.148f, 0.042f}, glm::vec3{0.122f, 0.172f, 0.056f},
                          static_cast<float>(0.25 + 0.55 * noise.coarse)),
                 coolNorthMossRgb, static_cast<float>(pointSample.aspectCoolnessMask));
    const glm::vec3 espressoHumusRgb = organicHumusSoilAlbedoRgb * 0.72f;
    const glm::vec3 litterDuffRgb =
        glm::mix(glm::mix(espressoHumusRgb, glm::vec3{0.238f, 0.128f, 0.056f},
                          static_cast<float>(0.36 + 0.54 * evaluateHermiteSmoothStep(
                                                               0.22, 0.78, 0.55 * noise.fine + 0.45 * microTuft))),
                 glm::mix(espressoHumusRgb, borealConiferCanopyAlbedoRgb * 1.42f,
                          static_cast<float>(0.45 + 0.35 * noise.medium)),
                 static_cast<float>(subBorealWeight));
    const double clearingWeight = std::clamp(
        pointSample.ridgeHeightFactor * (1.0 - 0.55 * pointSample.aspectCoolnessMask) * (0.52 + 0.40 * aridityShift) *
            evaluateHermiteSmoothStep(0.32, 0.76, 0.58 * noise.coarse + 0.42 * noise.medium) *
            (1.0 - 0.75 * pointSample.cradlePitMask),
        0.0, 1.0);
    const double tuftMossWeight =
        std::clamp(0.88 * pointSample.moundKnollMask * (0.68 + 0.32 * microTuft) +
                       0.36 * evaluateHermiteSmoothStep(0.35, 0.78, 0.55 * noise.fine + 0.45 * microTuft) *
                           (1.0 - pointSample.cradlePitMask),
                   0.0, 0.95);
    const double baseLitterWeight =
        std::clamp(0.34 * evaluateHermiteSmoothStep(0.28, 0.72, 0.52 * noise.coarse + 0.48 * noise.medium) *
                           (1.0 - 0.62 * pointSample.moundKnollMask) * (1.0 - 0.35 * pointSample.ridgeHeightFactor) +
                       0.88 * pointSample.cradlePitMask +
                       0.24 * pointSample.swaleMoistureMask * (1.0 - pointSample.moundKnollMask),
                   0.0, 0.94);

    glm::vec3 floorAlbedo = glm::mix(baseMossRgb,
                                     glm::mix(glm::vec3{0.112f, 0.165f, 0.050f}, glm::vec3{0.192f, 0.164f, 0.068f},
                                              static_cast<float>(0.35 + 0.32 * aridityShift)),
                                     static_cast<float>(clearingWeight));
    floorAlbedo = glm::mix(floorAlbedo,
                           glm::mix(glm::mix(glm::vec3{0.098f, 0.192f, 0.052f}, glm::vec3{0.152f, 0.188f, 0.082f},
                                             static_cast<float>(0.25 + 0.55 * microTuft)),
                                    tundraMossLichenAlbedoRgb * 0.92f, static_cast<float>(0.74 * subBorealWeight)),
                           static_cast<float>(tuftMossWeight));
    floorAlbedo = glm::mix(glm::mix(floorAlbedo, litterDuffRgb, static_cast<float>(baseLitterWeight)), espressoHumusRgb,
                           static_cast<float>(0.42 * pointSample.cradlePitMask * (1.0 - noise.fine))) *
                  static_cast<float>(0.84 + 0.16 * noise.medium + 0.12 * noise.fine + 0.08 * microTuft);

    const double depthBelowRimMeters =
        std::max(0.0, baseElevationMeters + pointSample.gullyRimElevationOffsetMeters - queryElevationMeters +
                          evaluateHumusCanopyFloorHorizonUndulationMeters(queryWorldPositionMeters, seed));
    ArchetypeSurfaceMatterSample surface{
        .linearAlbedoRgb = floorAlbedo,
        .roughness = std::lerp(0.94f, 0.88f, static_cast<float>(0.65 * baseLitterWeight + 0.35 * microTuft)),
        .stratigraphicBandPhase = static_cast<float>(std::clamp(depthBelowRimMeters / 10.0, 0.0, 1.0)),
        .primaryMatterClass = baseLitterWeight > 0.54 ? volumetricMatterSoilClayLoam : volumetricMatterOrganicTurfMoss,
        .secondaryMatterClass =
            baseLitterWeight > 0.54 ? volumetricMatterOrganicTurfMoss : volumetricMatterSoilClayLoam,
        .secondaryMatterBlend = static_cast<float>(std::clamp(0.26 + 0.35 * baseLitterWeight, 0.0, 1.0)),
    };

    constexpr glm::vec3 illuvialSubsoilOchreRgb{0.235f, 0.142f, 0.078f};
    const double carbonateShare = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const glm::vec3 parentRockRgb =
        glm::mix(coolFelsicGraniteAlbedoRgb * 0.62f, weatheredKarstLimestoneAlbedoRgb * 0.56f,
                 static_cast<float>(carbonateShare));
    overlayGravitationalDebris(surface, pointSample.moundSlumpMask * evaluateHermiteSmoothStep(0.28, 0.70, noise.fine),
                               glm::mix(humidAlluvialLoamAlbedoRgb * 0.72f, illuvialSubsoilOchreRgb,
                                        static_cast<float>(0.50 + 0.40 * microTuft)),
                               0.86f, volumetricMatterSoilClayLoam, 0.80, 0.45, false);
    overlayGravitationalDebris(surface,
                               (1.0 - evaluateHermiteSmoothStep(0.84, 0.94, clampedUpwardCosine)) *
                                   (1.0 - pointSample.gullyBankZoneMask) *
                                   evaluateHermiteSmoothStep(0.68, 0.84, 0.55 * noise.medium + 0.45 * noise.fine),
                               glm::mix(parentRockRgb, coolNorthMossRgb, static_cast<float>(0.35 * microTuft)), 0.76f,
                               volumetricMatterIgneousGranite, 0.82, 0.45, false);

    applyStratifiedSoilCutBankOverlay(
        surface,
        StratifiedSoilCutBankSpecification{
            .cutBankWeight = std::max((1.0 - evaluateHermiteSmoothStep(0.75, 0.91, clampedUpwardCosine)) *
                                          pointSample.gullyBankZoneMask,
                                      0.78 * pointSample.cutBankWallMask),
            .depthBelowRimMeters = depthBelowRimMeters,
            .heightAboveChannelMeters = std::max(
                0.0, queryElevationMeters - (baseElevationMeters + pointSample.channelFloorElevationOffsetMeters)),
            .rillWave = rillWave,
            .mesoPatchNoise = noise.medium,
            .finePatchNoise = noise.fine,
            .microTuftNoise = microTuft,
            .outerBendMask = pointSample.outerBendMask,
            .organicHorizonAlbedoLinear = organicHumusSoilAlbedoRgb * 0.64f,
            .mossCurtainAlbedoLinear = glm::vec3{0.048f, 0.114f, 0.036f},
            .topsoilHorizonAlbedoLinear = glm::mix(humidAlluvialLoamAlbedoRgb * 0.55f,
                                                   humidAlluvialLoamAlbedoRgb * 0.72f, static_cast<float>(noise.fine)),
            .subsoilDarkAlbedoLinear = glm::vec3{0.165f, 0.096f, 0.052f},
            .subsoilOchreAlbedoLinear = illuvialSubsoilOchreRgb,
            .parentBedrockAlbedoLinear = parentRockRgb,
            .parentBedrockMatterClass =
                carbonateShare > 0.50 ? volumetricMatterCarbonateLimestone : volumetricMatterIgneousGranite,
        });

    overlaySurficialWetZone(
        surface, pointSample.tributaryBedMask * (1.0 - pointSample.streamWaterMask),
        glm::mix(glm::vec3{0.052f, 0.112f, 0.058f}, glm::vec3{0.118f, 0.122f, 0.100f}, static_cast<float>(microTuft)),
        0.42f, 0.36f);
    const double gravelBarWeight =
        std::clamp(pointSample.gravelBarMask * (1.0 - pointSample.streamWaterMask), 0.0, 1.0);
    const glm::vec3 cobbleRgb = glm::mix(
        glm::mix(glm::vec3{0.108f, 0.114f, 0.120f}, glm::vec3{0.278f, 0.214f, 0.156f},
                 static_cast<float>(evaluateHermiteSmoothStep(0.18, 0.84, 0.45 * noise.fine + 0.55 * microTuft))),
        coolNorthMossRgb * 1.25f,
        static_cast<float>(0.75 * (1.0 - gravelBarWeight) * evaluateHermiteSmoothStep(0.32, 0.72, noise.fine)));
    overlaySurficialWetZone(surface, gravelBarWeight, cobbleRgb, 0.34f, 0.72f, false, true, volumetricMatterTalusScree,
                            volumetricMatterSoilClayLoam, 0.30f);
    overlaySurficialWetZone(
        surface, pointSample.streamWaterMask * evaluateHermiteSmoothStep(0.84, 0.96, clampedUpwardCosine),
        glm::mix(glm::vec3{0.056f, 0.138f, 0.114f}, glm::vec3{0.122f, 0.166f, 0.122f},
                 static_cast<float>(std::clamp(0.60 * pointSample.streamShallowFactor + 0.40 * microTuft, 0.0, 1.0))),
        0.07f, 1.0f, false, true, volumetricMatterTalusScree, volumetricMatterSoilClayLoam, 0.15f);
    finalizeArchetypeSurfaceMatterSample(surface, localTemperatureKelvin, 0.06f, 0.95f);
    return surface;
}

} // namespace derivean::engine::terrainArchetypes::detail
