#pragma once

#include "planet-surface/schema/PlanetSurfacePreparedFrame.hpp"
#include "planet-surface/service/VolumetricPlumeRenderer.hpp"
#include "terrain-bounce/schema/TerrainBounceUniforms.hpp"
#include "volumetric-clouds/schema/VolumetricCloudAdvectionUniforms.hpp"
#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"
#include "volumetric-shadows/schema/VolumetricShadowMapUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::volumetricShadows {

// Constructs texel-snapped 2-cascade light-space Beer Shadow Map bake uniforms coupling multi-layer clouds,
// 3D GPU advected clouds, and up to 16 active VolumetricPlume instances (smoke, ash, avalanche dust, spray).
// References: Lokovic & Veach (SIGGRAPH 2000); Hillaire (2020) (docs/credits.md).
inline void buildVolumetricBeerShadowBakeUniforms(
    const world::PlanetSurfacePreparedFrame& preparedFrame,
    const volumetricClouds::VolumetricCloudAdvectionSamplingUniforms& advectionSampling,
    const terrainBounce::TerrainBounceSamplingUniforms& terrainBounceSampling,
    const world::VolumetricPlumeRenderer* volumetricPlumeRenderer, bool clayGeometryMode,
    VolumetricBeerShadowBakeUniforms& bakeUniformsOut, bool hasTerrainBounceTexture = false) noexcept {
    bakeUniformsOut = {};

    const world::PlanetSurfaceUniforms& surfaceUniforms = preparedFrame.surfaceUniforms;
    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const float solarLuminosityScale = std::max(surfaceUniforms.solarIrradianceAndLightingOptions.x, 0.0f);
    const float cloudCoverage =
        std::clamp(surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z, 0.0f, 1.0f);
    const float cloudBaseAltitudeMeters = surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.x;
    const float cloudThicknessMeters =
        std::max(surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.y, 0.0f);
    const float cloudPeakExtinctionPerMeter =
        std::max(surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.w, 0.0f);
    const std::uint32_t activePlumeCount =
        volumetricPlumeRenderer != nullptr
            ? std::min(volumetricPlumeRenderer->uploadedInstanceCount(), volumetricBeerShadowMaximumPlumes)
            : 0U;

    const bool hasClouds = atmospherePressureScale > 0.0f && cloudCoverage > 1.0e-4f && cloudThicknessMeters > 1.0f &&
                           cloudPeakExtinctionPerMeter > 1.0e-8f;
    const bool hasPlumes = activePlumeCount > 0U;
    const glm::vec3 sunWorldDirectionRaw = glm::vec3(preparedFrame.sunDirectionWorldUnit);
    const float sunDirectionLength = glm::length(sunWorldDirectionRaw);
    const glm::vec3 sunWorldUnit =
        sunDirectionLength > 1.0e-5f ? (sunWorldDirectionRaw / sunDirectionLength) : glm::vec3{0.0f, 1.0f, 0.0f};
    const float sunElevationCosine = glm::dot(glm::vec3(preparedFrame.chartUpAxis), sunWorldUnit);
    const bool shadowActive =
        !clayGeometryMode && (hasClouds || hasPlumes) && solarLuminosityScale > 1.0e-5f && sunElevationCosine > -0.02f;

    // Build stable orthonormal light-space basis anchored to planetary chart orientation so cascades never spin.
    glm::vec3 referenceAxis = glm::vec3(preparedFrame.chartUpAxis);
    if (std::abs(glm::dot(referenceAxis, sunWorldUnit)) > 0.96f) {
        referenceAxis = glm::vec3(preparedFrame.chartSouthAxis);
    }
    const glm::vec3 lightRightWorldUnit = glm::normalize(glm::cross(referenceAxis, sunWorldUnit));
    const glm::vec3 lightUpWorldUnit = glm::normalize(glm::cross(sunWorldUnit, lightRightWorldUnit));

    const glm::vec3 observerWorldPositionMeters = glm::vec3(preparedFrame.skyUniforms.observerPositionMeters);
    const float planetRadiusMeters = std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f);
    const float observerLightX = glm::dot(observerWorldPositionMeters, lightRightWorldUnit);
    const float observerLightY = glm::dot(observerWorldPositionMeters, lightUpWorldUnit);
    const float observerLightDepth = glm::dot(observerWorldPositionMeters, sunWorldUnit);

    // Texel-snap both cascades in light space to eliminate sub-texel shadow crawling during camera motion.
    const float cascadeZeroTexelMeters = (2.0f * volumetricBeerShadowCascadeZeroHalfExtentMeters) /
                                         static_cast<float>(volumetricBeerShadowResolutionTexels);
    const float cascadeOneTexelMeters = (2.0f * volumetricBeerShadowCascadeOneHalfExtentMeters) /
                                        static_cast<float>(volumetricBeerShadowResolutionTexels);
    const float cascadeZeroCenterX =
        std::floor(observerLightX / cascadeZeroTexelMeters + 0.5f) * cascadeZeroTexelMeters;
    const float cascadeZeroCenterY =
        std::floor(observerLightY / cascadeZeroTexelMeters + 0.5f) * cascadeZeroTexelMeters;
    const float cascadeOneCenterX = std::floor(observerLightX / cascadeOneTexelMeters + 0.5f) * cascadeOneTexelMeters;
    const float cascadeOneCenterY = std::floor(observerLightY / cascadeOneTexelMeters + 0.5f) * cascadeOneTexelMeters;

    const float safeSunSlope = std::max(sunElevationCosine, 0.16f);
    const float effectiveShadowSpanMeters =
        hasClouds ? std::clamp((cloudThicknessMeters * 1.15f) / safeSunSlope, 450.0f, 18000.0f) : 180.0f;
    const float meanRegionalOpticalDepth =
        hasClouds
            ? (cloudPeakExtinctionPerMeter * cloudThicknessMeters * (0.35f + 0.65f * cloudCoverage) * cloudCoverage)
            : 0.0f;
    const float cloudAsymmetry =
        std::clamp(surfaceUniforms.atmosphericOptics.cloudAlbedoAndPhaseAsymmetry.w, 0.45f, 0.85f);
    const float eddingtonDiffuseTransmission =
        1.0f / (1.0f + 0.75f * (1.0f - cloudAsymmetry) * meanRegionalOpticalDepth);

    auto& header = bakeUniformsOut.header;
    header.lightRightWorldAndCascadeZeroHalfExtent = {lightRightWorldUnit,
                                                      volumetricBeerShadowCascadeZeroHalfExtentMeters};
    header.lightUpWorldAndCascadeOneHalfExtent = {lightUpWorldUnit, volumetricBeerShadowCascadeOneHalfExtentMeters};
    header.lightDirectionWorldAndActiveFlag = {sunWorldUnit, shadowActive ? 1.0f : 0.0f};
    header.cascadeZeroOriginAndSpanMeters = {
        cascadeZeroCenterX - volumetricBeerShadowCascadeZeroHalfExtentMeters,
        cascadeZeroCenterY - volumetricBeerShadowCascadeZeroHalfExtentMeters,
        observerLightDepth,
        effectiveShadowSpanMeters,
    };
    header.cascadeOneOriginAndOvercastMetrics = {
        cascadeOneCenterX - volumetricBeerShadowCascadeOneHalfExtentMeters,
        cascadeOneCenterY - volumetricBeerShadowCascadeOneHalfExtentMeters,
        meanRegionalOpticalDepth,
        eddingtonDiffuseTransmission,
    };
    header.chartEastWorldAndPlanetRadius = {glm::vec3(preparedFrame.chartEastAxis), planetRadiusMeters};
    header.chartUpWorldAndCloudBaseAltitude = {glm::vec3(preparedFrame.chartUpAxis), cloudBaseAltitudeMeters};
    header.chartSouthWorldAndCloudTopAltitude = {glm::vec3(preparedFrame.chartSouthAxis),
                                                 cloudBaseAltitudeMeters + cloudThicknessMeters};
    header.observerWorldPositionAndCloudCoverage = {observerWorldPositionMeters, hasClouds ? cloudCoverage : 0.0f};
    header.localObserverChartAndPlumeCount = {
        glm::vec3(surfaceUniforms.localObserverAndSolarRadiusRadians),
        static_cast<float>(activePlumeCount),
    };
    header.terrainBounceMeanRadianceAndAlbedo = {
        glm::vec3(terrainBounceSampling.fallbackBounceRadianceAndCloudBaseMeters),
        terrainBounceSampling.chartSouthWorldAndCloudAlbedo.w,
    };
    header.reservedHeaderPadding[0U] = {
        surfaceUniforms.solarIrradianceAndLightingOptions.y,
        (hasTerrainBounceTexture && terrainBounceSampling.originChartAndInverseExtentMeters.w > 0.5f &&
         terrainBounceSampling.chartEastWorldAndBounceScale.w > 1.0e-4f)
            ? terrainBounceSampling.chartEastWorldAndBounceScale.w
            : 0.0f,
        0.0f,
        0.0f,
    };

    bakeUniformsOut.atmosphericOptics = surfaceUniforms.atmosphericOptics;
    bakeUniformsOut.advectionSampling = advectionSampling;

    if (activePlumeCount > 0U && volumetricPlumeRenderer != nullptr) {
        const auto sourceWords = volumetricPlumeRenderer->packedInstanceWords();
        const std::size_t copyWordCount = std::min(sourceWords.size(), static_cast<std::size_t>(activePlumeCount) *
                                                                           volumetricBeerShadowWordsPerPlume);
        for (std::size_t wordIndex = 0U; wordIndex < copyWordCount; ++wordIndex) {
            bakeUniformsOut.packedPlumeWords[wordIndex] = sourceWords[wordIndex];
        }
    }
}

} // namespace derivean::render::volumetricShadows
