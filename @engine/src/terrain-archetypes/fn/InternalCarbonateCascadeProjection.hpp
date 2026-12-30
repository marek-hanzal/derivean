#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeDetail.hpp"
#include "terrain-archetypes/fn/InternalCarbonateCascadeField.hpp"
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

// Layer 5 projection for carbonate cascade terraces composing Layer 1 karst limestone substrate with Layer 4 shared
// biosphere canopy/moss, mirror-flat rimstone pool, and aerated waterfall spillway operators (Plummer & Busenberg
// 1982).
[[nodiscard]] inline ArchetypeSurfaceMatterSample projectCarbonateCascadeSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const CarbonateCascadePointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double localTemperatureKelvin = evaluateLapseRateTemperatureKelvin(worldContext, queryElevationMeters);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;
    const core::Vector3Double radialUnitDirection =
        resolveQuerySurfaceUnitDirection(queryWorldPositionMeters, worldContext);
    const MultiScaleSurfaceNoiseSample noise = sampleThreeScaleSurfaceNoise(
        queryWorldPositionMeters, seed, 58.0, 16.0, 4.5, 0x43414D415431ULL, 0x43414D415432ULL, 0x43414D415433ULL);
    const double fluteWave =
        evaluateCarbonateCascadeCurtainFluteWave(queryWorldPositionMeters, radialUnitDirection, seed);
    const double vegetationCover = evaluateBiosphereSupplyFraction(worldContext, 0.05, 0.32);

    const double hillsideSlopeMask = evaluateHermiteSmoothStep(0.46, 0.72, clampedUpwardCosine);
    ArchetypeSurfaceMatterSample surface{
        .linearAlbedoRgb =
            glm::mix(glm::mix(paleLimestoneChalkAlbedoRgb * 0.90f, aridLimestoneBuffStrataAlbedoRgb * 0.94f,
                              static_cast<float>(0.35 + 0.45 * noise.coarse)),
                     weatheredKarstLimestoneAlbedoRgb, static_cast<float>(0.25 + 0.35 * noise.medium)),
        .roughness = limestoneBedrockRoughness,
        .stratigraphicBandPhase = static_cast<float>(std::clamp(0.5 + 0.42 * fluteWave, 0.0, 1.0)),
        .primaryMatterClass = volumetricMatterCarbonateLimestone,
        .secondaryMatterClass = volumetricMatterSoilClayLoam,
        .secondaryMatterBlend = static_cast<float>(std::clamp(0.24 + 0.22 * (1.0 - hillsideSlopeMask), 0.0, 1.0)),
    };
    const glm::vec3 karstForestRgb =
        glm::mix(glm::mix(borealConiferCanopyAlbedoRgb * 1.45f, temperateWoodlandCanopyAlbedoRgb * 1.32f,
                          static_cast<float>(0.35 + 0.55 * noise.coarse)),
                 glm::mix(humidMeadowGrassAlbedoRgb * 0.88f, tundraMossLichenAlbedoRgb * 0.90f,
                          static_cast<float>(0.35 + 0.45 * noise.medium)),
                 static_cast<float>(
                     0.28 + 0.42 * evaluateHermiteSmoothStep(0.28, 0.78, 0.65 * noise.medium + 0.35 * noise.fine)));
    overlayBiosphereGroundcover(surface, hillsideSlopeMask, vegetationCover, karstForestRgb,
                                vegetationGroundcoverRoughness, volumetricMatterCarbonateLimestone, 1.0, 0.50, true,
                                true, surface.secondaryMatterBlend);
    surface.linearAlbedoRgb *= static_cast<float>(0.86 + 0.18 * noise.medium + 0.08 * noise.fine);

    // Local exception: scalloped travertine gour lip and damp fluted curtain chemistry coupled to carbonate cascade
    // morphology (travertineRimMask, damCurtainWallMask, fluteWave).
    const double fluteRidgeFactor = 0.5 + 0.5 * fluteWave;
    constexpr glm::vec3 sunlitIvoryRgb{0.76f, 0.72f, 0.64f};
    constexpr glm::vec3 dampFlutedRgb{0.58f, 0.52f, 0.42f};
    const double travertineWeight = std::clamp(
        std::max({pointSample.corridorInteriorMask, pointSample.travertineRimMask, pointSample.damCurtainWallMask}),
        0.0, 1.0);
    const double wallCurtainRatio =
        std::clamp(pointSample.damCurtainWallMask * (1.0 - 0.62 * pointSample.travertineRimMask) +
                       (1.0 - evaluateHermiteSmoothStep(0.55, 0.85, clampedUpwardCosine)) *
                           pointSample.corridorInteriorMask * 0.40,
                   0.0, 1.0);
    ArchetypeSurfaceMatterSample travertineSurface{
        .linearAlbedoRgb =
            glm::mix(glm::mix(dampFlutedRgb, sunlitIvoryRgb,
                              static_cast<float>(0.72 + 0.22 * evaluateHermiteSmoothStep(0.20, 0.85, noise.fine))),
                     glm::mix(glm::vec3{0.42f, 0.37f, 0.29f}, glm::mix(dampFlutedRgb, sunlitIvoryRgb * 0.96f, 0.44f),
                              static_cast<float>(0.32 + 0.58 * fluteRidgeFactor)),
                     static_cast<float>(wallCurtainRatio)),
        .roughness = std::lerp(0.64f, 0.52f, static_cast<float>(wallCurtainRatio)),
    };
    const double shoulderMossBase = evaluateHermiteSmoothStep(0.32, 0.72, 0.55 * noise.medium + 0.45 * noise.fine) *
                                    evaluateHermiteSmoothStep(0.36, 0.88, pointSample.lateralNormalizedDistance) *
                                    (1.0 - pointSample.poolWaterMask) * (1.0 - pointSample.spillwayWaterfallMask) *
                                    (1.0 - 0.62 * pointSample.travertineRimMask);
    overlayBiosphereGroundcover(travertineSurface, shoulderMossBase, vegetationCover,
                                glm::mix(tundraMossLichenAlbedoRgb * 0.88f, humidMeadowGrassAlbedoRgb * 0.90f,
                                         static_cast<float>(0.40 + 0.45 * noise.coarse)),
                                0.85f, volumetricMatterCarbonateLimestone, 0.72, 0.45, false);
    surface.linearAlbedoRgb =
        glm::mix(surface.linearAlbedoRgb, travertineSurface.linearAlbedoRgb, static_cast<float>(travertineWeight));
    surface.roughness = std::lerp(surface.roughness, travertineSurface.roughness, static_cast<float>(travertineWeight));
    surface.wetnessFraction = static_cast<float>(std::lerp(0.14, 0.48, wallCurtainRatio) * travertineWeight);
    if (travertineWeight > 0.45) {
        surface.primaryMatterClass = volumetricMatterCarbonateLimestone;
        surface.secondaryMatterClass = volumetricMatterEvaporiteSalt;
        surface.secondaryMatterBlend =
            static_cast<float>(std::clamp(0.18 + 0.28 * pointSample.travertineRimMask, 0.0, 1.0));
    }

    const double poolShallowMix = std::clamp(
        0.72 * pointSample.poolShallowRimFactor + 0.18 * pointSample.poolToneSeed + 0.12 * noise.medium, 0.0, 1.0);
    overlaySurficialWetZone(
        surface, pointSample.poolWaterMask * evaluateHermiteSmoothStep(0.82, 0.95, clampedUpwardCosine),
        glm::mix(glm::vec3{0.055f, 0.37f, 0.44f}, glm::vec3{0.16f, 0.57f, 0.59f}, static_cast<float>(poolShallowMix)),
        0.06f, 1.0f, false, true, volumetricMatterCarbonateLimestone, volumetricMatterEvaporiteSalt, 0.25f);
    const double cascadeFoamWeight =
        std::clamp(std::max(pointSample.spillwayWaterfallMask * (0.72 + 0.28 * fluteRidgeFactor),
                            0.86 * pointSample.waterfallSplashMask),
                   0.0, 1.0);
    const double frothBrightening =
        std::clamp(0.48 * pointSample.waterfallSplashMask + 0.34 * fluteRidgeFactor + 0.18 * noise.fine, 0.0, 1.0);
    overlaySurficialWetZone(
        surface, cascadeFoamWeight,
        glm::mix(glm::vec3{0.58f, 0.78f, 0.82f}, glm::vec3{0.80f, 0.90f, 0.92f}, static_cast<float>(frothBrightening)),
        0.14f, 0.95f);
    finalizeArchetypeSurfaceMatterSample(surface, localTemperatureKelvin, 0.05f, 0.96f);
    return surface;
}

} // namespace derivean::engine::terrainArchetypes::detail
