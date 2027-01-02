#pragma once

#include "eclipse-light/fn/EvaluateSolarDiscVisibility.hpp"
#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "terrain-bounce/constant/TerrainBounceConstants.hpp"
#include "terrain-bounce/schema/TerrainBounceUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::terrainBounce {

// Computes physically grounded Terrain-to-Cloud Bounce bake & sampling uniforms from the authoritative
// SurfaceLightingClipmap, atmospheric optics, and active volcanic/impact thermal plumes.
// References: Warren (2019); Hudson & Warren (2007); Key et al. (2001); Malinka et al. (2016) (docs/credits.md).
inline void buildTerrainBounceUniforms(const world::PlanetSurfacePreparedFrame& preparedFrame,
                                       const world::SurfaceLightingClipmap* surfaceClipmap,
                                       const world::VolumetricPlumeRenderer* volumetricPlumeRenderer,
                                       TerrainBounceBakeUniforms& bakeUniformsOut,
                                       TerrainBounceSamplingUniforms& samplingUniformsOut) noexcept {
    bakeUniformsOut = {};
    samplingUniformsOut = {};

    const world::PlanetSurfaceUniforms& surfaceUniforms = preparedFrame.surfaceUniforms;
    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const world::ExtractedCloudDeckParameters cloudDeck =
        world::extractCloudDeckParameters(surfaceUniforms.atmosphericOptics);
    const float cloudCoverage = cloudDeck.coverage;
    const float cloudBaseAltitudeMeters = cloudDeck.baseAltitudeMeters;
    const float cloudThicknessMeters = cloudDeck.thicknessMeters;
    const float cloudPeakExtinctionPerMeter = cloudDeck.peakExtinctionPerMeter;
    const bool clipmapReady = surfaceClipmap != nullptr && surfaceClipmap->hasBakedLighting() &&
                              surfaceClipmap->heightRadianceTexture() != nullptr &&
                              surfaceClipmap->albedoTexture() != nullptr && surfaceClipmap->sampler() != nullptr;
    const bool hasValleyHaze = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.w > 1.0f;
    const bool hasThermalPlumes =
        volumetricPlumeRenderer != nullptr && volumetricPlumeRenderer->uploadedInstanceCount() > 0U;

    if (atmospherePressureScale <= 0.0f || (cloudCoverage <= 1.0e-4f && !hasValleyHaze && !hasThermalPlumes)) {
        return;
    }

    // Snap the +/-32.768 km bounce window to exact 1,024 m texel coordinates to eliminate camera-motion shimmer.
    const float eyeChartEastMeters = surfaceUniforms.eyeMetersAndRadius.x;
    const float eyeChartSouthMeters = surfaceUniforms.eyeMetersAndRadius.z;
    const float snappedCenterEastMeters =
        std::floor(eyeChartEastMeters / terrainBounceTexelSpacingMeters + 0.5f) * terrainBounceTexelSpacingMeters;
    const float snappedCenterSouthMeters =
        std::floor(eyeChartSouthMeters / terrainBounceTexelSpacingMeters + 0.5f) * terrainBounceTexelSpacingMeters;
    const float originEastMeters = snappedCenterEastMeters - terrainBounceHalfExtentMeters;
    const float originSouthMeters = snappedCenterSouthMeters - terrainBounceHalfExtentMeters;

    // Effective cloud-base spherical albedo alpha_c for multiple-reflection Ice Blink amplification
    // 1 / (1 - alpha_surface * alpha_cloud) (Warren 2019; Hudson & Warren 2007).
    const float characteristicCloudOpticalDepth =
        cloudPeakExtinctionPerMeter * cloudThicknessMeters * (0.28f + 0.52f * cloudCoverage);
    const float cloudAsymmetry =
        std::clamp(surfaceUniforms.atmosphericOptics.cloudAlbedoAndPhaseAsymmetry.w, 0.45f, 0.85f);
    const float eddingtonDiffuseTransmission =
        1.0f / (1.0f + 0.75f * (1.0f - cloudAsymmetry) * characteristicCloudOpticalDepth);
    const float effectiveCloudBaseAlbedo =
        std::clamp((1.0f - eddingtonDiffuseTransmission) * cloudCoverage * 0.88f, 0.0f, 0.78f);

    // Direct solar attenuation passing through mean cloud cover vs Eddington diffuse sky irradiance at ground,
    // modulated continuously by local solar eclipse totality/penumbra so eclipsed terrain never glows at noon
    // intensity.
    const float safePlanetRadiusMeters = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
    const glm::dvec3 localObserverInPlanetRadii = glm::dvec3{surfaceUniforms.localObserverAndSolarRadiusRadians.x,
                                                             surfaceUniforms.localObserverAndSolarRadiusRadians.y,
                                                             surfaceUniforms.localObserverAndSolarRadiusRadians.z} /
                                                  static_cast<double>(safePlanetRadiusMeters);
    const float solarEclipseVisibility = (surfaceUniforms.regionalGeometry.y != 0U)
                                             ? static_cast<float>(world::evaluatePlanetPointSolarEclipseVisibility(
                                                   localObserverInPlanetRadii, surfaceUniforms.localEclipseGeometry))
                                             : 1.0f;
    const float solarLuminosityScale =
        std::max(surfaceUniforms.solarIrradianceAndLightingOptions.x, 0.0f) * solarEclipseVisibility;
    const glm::vec3 localSunUnit = glm::length(glm::vec3(surfaceUniforms.localSunAndCellsPerSide)) > 1.0e-5f
                                       ? glm::normalize(glm::vec3(surfaceUniforms.localSunAndCellsPerSide))
                                       : glm::vec3{0.0f, 1.0f, 0.0f};
    const float solarZenithCosine = std::clamp(localSunUnit.y, -1.0f, 1.0f);
    const float daylightWeight = std::clamp((solarZenithCosine + 0.08f) / 0.30f, 0.0f, 1.0f);
    const float smoothDaylight = daylightWeight * daylightWeight * (3.0f - 2.0f * daylightWeight);
    const float directSunTransmission =
        std::exp(-characteristicCloudOpticalDepth * 0.55f / std::max(solarZenithCosine, 0.18f));
    const float directCloudShadowScale =
        std::clamp(1.0f - cloudCoverage * (1.0f - directSunTransmission), 0.05f, 1.0f) * solarEclipseVisibility;

    // Reference solar irradiance / pi (= 1.15) scaled by Eddington diffuse sky dome transmission so snow/ice under
    // bright overcast receives strong diffuse illumination that bounces back up into cloud undersides ("Ice Blink").
    constexpr float referenceSolarIrradianceOverPi = 1.15f;
    const glm::vec3 rawMultiScatterTint =
        glm::max(glm::vec3(surfaceUniforms.atmosphericOptics.multiScatterTintAndSurfaceSunTransmittance),
                 glm::vec3{0.0f, 0.0f, 0.0f});
    const float peakMultiScatterChannel =
        std::max({rawMultiScatterTint.x, rawMultiScatterTint.y, rawMultiScatterTint.z});
    const glm::vec3 multiScatterTint =
        peakMultiScatterChannel > 1.0e-4f ? rawMultiScatterTint : glm::vec3{0.35f, 0.42f, 0.52f};
    const float skyIrradianceBoost =
        std::max(surfaceUniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w, 0.18f);
    const float solarAirFactor = std::max(solarZenithCosine, 0.0f) * 0.65f + 0.35f * smoothDaylight;
    const glm::vec3 diffuseSkyIrradianceRgb =
        multiScatterTint * (referenceSolarIrradianceOverPi * solarLuminosityScale * smoothDaylight *
                            (skyIrradianceBoost * 0.32f +
                             eddingtonDiffuseTransmission * solarAirFactor * (0.42f + 0.45f * cloudCoverage)));

    const glm::vec3 planetaryThermalFallbackRgb = glm::max(
        glm::vec3(surfaceUniforms.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction), glm::vec3{0.0f});

    // Pack up to 8 active glowing thermal plumes (volcanic fissures / incandescent bolide plumes) for local underglow.
    std::uint32_t packedThermalPlumeCount = 0U;
    if (volumetricPlumeRenderer != nullptr && volumetricPlumeRenderer->uploadedInstanceCount() > 0U) {
        const auto packedWords = volumetricPlumeRenderer->packedInstanceWords();
        constexpr std::size_t stride = world::VolumetricPlumeRenderer::packedWordsPerPlumeInstance;
        const std::size_t plumeCount = packedWords.size() / stride;
        for (std::size_t plumeIndex = 0U;
             plumeIndex < plumeCount && packedThermalPlumeCount < terrainBounceMaximumThermalPlumes; ++plumeIndex) {
            const glm::vec4 centerAndRadius = packedWords[plumeIndex * stride + 0U];
            const glm::vec4 thermalParameters = packedWords[plumeIndex * stride + 4U];
            const float peakKelvin = std::max(thermalParameters.x, thermalParameters.y);
            if (peakKelvin <= 650.0f) {
                continue;
            }
            const float thermalIntensity = std::clamp((peakKelvin - 650.0f) / 1400.0f, 0.0f, 4.0f);
            const glm::vec3 fieryTint = glm::mix(glm::vec3{1.0f, 0.14f, 0.02f}, glm::vec3{1.0f, 0.52f, 0.14f},
                                                 std::clamp((peakKelvin - 900.0f) / 1600.0f, 0.0f, 1.0f));
            const float plumeChartEast = eyeChartEastMeters + centerAndRadius.x;
            const float plumeChartSouth = eyeChartSouthMeters + centerAndRadius.z;
            const float footprintRadiusMeters = std::max(centerAndRadius.w * 4.5f, terrainBounceTexelSpacingMeters);
            bakeUniformsOut.thermalPlumeChartCenterAndRadius[packedThermalPlumeCount] = {
                plumeChartEast, plumeChartSouth, footprintRadiusMeters, 0.0f};
            bakeUniformsOut.thermalPlumeEmissionRadiance[packedThermalPlumeCount] = {
                fieryTint * (thermalIntensity * thermalIntensity * 2.4f), 0.0f};
            ++packedThermalPlumeCount;
        }
    }

    bakeUniformsOut.originChartAndTexelSpacingMeters = {originEastMeters, originSouthMeters,
                                                        terrainBounceTexelSpacingMeters, 1.0f};
    bakeUniformsOut.diffuseSkyIrradianceAndCloudBaseAlbedo = {diffuseSkyIrradianceRgb, effectiveCloudBaseAlbedo};
    bakeUniformsOut.planetaryThermalFallbackAndCloudShadowScale = {planetaryThermalFallbackRgb, directCloudShadowScale};
    bakeUniformsOut.plumeCountClipmapAndPlanetRadius = {
        static_cast<float>(packedThermalPlumeCount),
        clipmapReady ? 1.0f : 0.0f,
        std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f),
        0.0f,
    };
    if (clipmapReady) {
        bakeUniformsOut.surfaceClipmap = surfaceClipmap->uniforms();
    }

    const glm::vec3 fallbackBounceRgb =
        planetaryThermalFallbackRgb +
        diffuseSkyIrradianceRgb * 0.16f * (1.0f / (1.0f - 0.18f * effectiveCloudBaseAlbedo));
    samplingUniformsOut.originChartAndInverseExtentMeters = {
        originEastMeters,
        originSouthMeters,
        1.0f / terrainBounceFullExtentMeters,
        1.0f,
    };
    samplingUniformsOut.chartEastWorldAndBounceScale = {
        glm::vec3(preparedFrame.chartEastAxis),
        1.0f,
    };
    samplingUniformsOut.chartSouthWorldAndCloudAlbedo = {
        glm::vec3(preparedFrame.chartSouthAxis),
        effectiveCloudBaseAlbedo,
    };
    samplingUniformsOut.fallbackBounceRadianceAndCloudBaseMeters = {
        fallbackBounceRgb,
        cloudBaseAltitudeMeters,
    };
}

} // namespace derivean::render::terrainBounce
