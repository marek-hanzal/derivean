#pragma once

#include "planet-surface/schema/SurfaceFrameIdentity.hpp"
#include "volumetric-fog/constant/VolumetricFogConstants.hpp"
#include "volumetric-fog/schema/VolumetricFogPassInputs.hpp"
#include "volumetric-fog/schema/VolumetricFogUniforms.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::volumetricFog {

[[nodiscard]] inline glm::vec4 buildVolumetricFogDepthDistributionParameters(float nearPlaneMeters,
                                                                             float farPlaneMeters) noexcept {
    const float safeNearMeters = std::max(nearPlaneMeters, 0.05f);
    const float safeFarMeters = std::max(farPlaneMeters, safeNearMeters * 2.0f);
    const float baseTwoLogarithmRatio = std::log2(safeFarMeters / safeNearMeters);
    return glm::vec4{safeNearMeters, safeFarMeters, baseTwoLogarithmRatio,
                     1.0f / std::max(baseTwoLogarithmRatio, 1.0e-5f)};
}

[[nodiscard]] inline bool isVolumetricFogPassActive(const VolumetricFogPassInputs& inputs) noexcept {
    if (!inputs.enableVolumetricFog || inputs.clayGeometryMode || inputs.unjitteredSurfaceUniforms == nullptr ||
        inputs.cameraFrameUniforms == nullptr) {
        return false;
    }
    const float atmospherePressureScale = inputs.unjitteredSurfaceUniforms->solarIrradianceAndLightingOptions.z;
    const float densityMultiplier = inputs.densityMultiplier;
    return std::isfinite(atmospherePressureScale) && atmospherePressureScale > 1.0e-4f &&
           std::isfinite(densityMultiplier) && densityMultiplier > 1.0e-4f;
}

[[nodiscard]] inline bool isVolumetricFogTemporalHistoryReusable(
    const VolumetricFogTemporalHistoryState& committedHistory, const world::SurfaceFrameIdentity& currentIdentity,
    const glm::vec3& currentEyeProjectedMeters, const glm::vec3& currentCameraLookUnit,
    const glm::vec3& currentSunDirectionUnit, float currentLiveSurfaceElapsedSeconds,
    float currentAtmospherePressureScale, float currentGroundFogExtinction, float currentCloudCoverage,
    float currentLunarIrradianceScale, float currentDensityMultiplier, bool currentSolarEclipseActive,
    glm::vec3& cameraDisplacementMetersOut) noexcept {
    cameraDisplacementMetersOut = glm::vec3{0.0f, 0.0f, 0.0f};
    if (!committedHistory.valid || !committedHistory.frameIdentity.matchesSolidSurface(currentIdentity)) {
        return false;
    }
    if (committedHistory.solarEclipseActive != currentSolarEclipseActive ||
        std::abs(committedHistory.atmospherePressureScale - currentAtmospherePressureScale) > 0.05f ||
        std::abs(committedHistory.groundFogExtinction - currentGroundFogExtinction) > 1.0e-4f ||
        std::abs(committedHistory.cloudCoverage - currentCloudCoverage) > 0.05f ||
        std::abs(committedHistory.lunarIrradianceScale - currentLunarIrradianceScale) > 0.02f ||
        std::abs(committedHistory.densityMultiplier - currentDensityMultiplier) > 0.05f) {
        return false;
    }
    const glm::vec3 displacementMeters = currentEyeProjectedMeters - committedHistory.eyeProjectedMeters;
    const float displacementLengthMeters = glm::length(displacementMeters);
    if (!std::isfinite(displacementLengthMeters) ||
        displacementLengthMeters > volumetricFogMaximumTemporalDisplacementMeters) {
        return false;
    }
    if (glm::dot(currentCameraLookUnit, committedHistory.cameraLookUnit) <
        volumetricFogMinimumTemporalLookDirectionCosine) {
        return false;
    }
    if (glm::dot(currentSunDirectionUnit, committedHistory.sunDirectionUnit) <
        volumetricFogMinimumTemporalSunDirectionCosine) {
        return false;
    }
    const float clockDeltaSeconds =
        std::abs(currentLiveSurfaceElapsedSeconds - committedHistory.liveSurfaceElapsedSeconds);
    if (!std::isfinite(clockDeltaSeconds) || clockDeltaSeconds > volumetricFogMaximumTemporalClockJumpSeconds) {
        return false;
    }
    cameraDisplacementMetersOut = displacementMeters;
    return true;
}

[[nodiscard]] inline VolumetricFogInjectUniforms buildVolumetricFogInjectUniforms(
    const VolumetricFogPassInputs& inputs, const VolumetricFogTemporalHistoryState& committedHistory,
    std::uint32_t rollingFrameIndex, std::uint32_t activeLocalLightCount, bool& temporalHistoryValidOut,
    VolumetricFogTemporalHistoryState& stagedHistoryOut) noexcept {
    const world::PlanetSurfaceUniforms& surfaceUniforms = *inputs.unjitteredSurfaceUniforms;
    const glm::vec3 currentEyeProjectedMeters{surfaceUniforms.eyeMetersAndRadius.x,
                                              surfaceUniforms.eyeMetersAndRadius.y,
                                              surfaceUniforms.eyeMetersAndRadius.z};
    const glm::vec3 rawSunDirection{surfaceUniforms.localSunAndCellsPerSide.x,
                                    surfaceUniforms.localSunAndCellsPerSide.y,
                                    surfaceUniforms.localSunAndCellsPerSide.z};
    const float sunDirectionLength = glm::length(rawSunDirection);
    const glm::vec3 currentSunDirectionUnit =
        sunDirectionLength > 1.0e-5f ? (rawSunDirection / sunDirectionLength) : glm::vec3{0.0f, 1.0f, 0.0f};
    const glm::vec3 rawCameraLook{inputs.cameraFrameUniforms->viewLookAndNearPlaneMeters.x,
                                  inputs.cameraFrameUniforms->viewLookAndNearPlaneMeters.y,
                                  inputs.cameraFrameUniforms->viewLookAndNearPlaneMeters.z};
    const float cameraLookLength = glm::length(rawCameraLook);
    const glm::vec3 currentCameraLookUnit =
        cameraLookLength > 1.0e-5f ? (rawCameraLook / cameraLookLength) : glm::vec3{0.0f, 0.0f, -1.0f};
    const float liveSurfaceElapsedSeconds = surfaceUniforms.solarIrradianceAndLightingOptions.y;
    const float currentAtmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const float currentGroundFogExtinction =
        surfaceUniforms.atmosphericOptics.lowerBoundaryThermalRadianceAndFogExtinction.w;
    const float currentCloudCoverage = surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.z;
    const float currentLunarIrradianceScale = surfaceUniforms.localMoonDirectionAndIrradianceScale.w;
    const float currentDensityMultiplier = std::clamp(inputs.densityMultiplier, 0.0f, 8.0f);
    const bool solarEclipseActive = surfaceUniforms.regionalGeometry.y != 0U;

    glm::vec3 cameraDisplacementMeters{0.0f, 0.0f, 0.0f};
    temporalHistoryValidOut = isVolumetricFogTemporalHistoryReusable(
        committedHistory, inputs.frameIdentity, currentEyeProjectedMeters, currentCameraLookUnit,
        currentSunDirectionUnit, liveSurfaceElapsedSeconds, currentAtmospherePressureScale, currentGroundFogExtinction,
        currentCloudCoverage, currentLunarIrradianceScale, currentDensityMultiplier, solarEclipseActive,
        cameraDisplacementMeters);

    stagedHistoryOut = VolumetricFogTemporalHistoryState{
        .valid = true,
        .frameIdentity = inputs.frameIdentity,
        .unjitteredViewProjection = surfaceUniforms.viewProjection,
        .eyeProjectedMeters = currentEyeProjectedMeters,
        .cameraLookUnit = currentCameraLookUnit,
        .sunDirectionUnit = currentSunDirectionUnit,
        .liveSurfaceElapsedSeconds = liveSurfaceElapsedSeconds,
        .atmospherePressureScale = currentAtmospherePressureScale,
        .groundFogExtinction = currentGroundFogExtinction,
        .cloudCoverage = currentCloudCoverage,
        .lunarIrradianceScale = currentLunarIrradianceScale,
        .densityMultiplier = currentDensityMultiplier,
        .solarEclipseActive = solarEclipseActive,
    };

    const bool cloudShadowActive = currentCloudCoverage > 1.0e-4f;
    const bool hierarchicalDepthActive =
        inputs.hierarchicalDepthPyramidTexture != nullptr && inputs.hierarchicalDepthPyramidMipCount > 0U;

    std::uint32_t featureFlags = 0U;
    if (inputs.sparseSignedDistanceActive && inputs.sparseSignedDistanceBrickAtlasTexture != nullptr &&
        inputs.sparseSignedDistanceIndirectionTexture != nullptr &&
        inputs.sparseSignedDistanceGridStateBuffer != nullptr) {
        featureFlags |= volumetricFogFeatureFlagSparseSignedDistanceActive;
    }
    if (inputs.columnContextClipmapActive && inputs.columnContextClipmapBuffer != nullptr &&
        inputs.sparseSignedDistanceGridStateBuffer != nullptr) {
        featureFlags |= volumetricFogFeatureFlagColumnContextClipmapActive;
    }
    if (inputs.virtualShadowMapActive && inputs.virtualShadowPhysicalAtlasTexture != nullptr &&
        inputs.virtualShadowPageTableBuffer != nullptr && inputs.virtualShadowMapUniforms != nullptr) {
        featureFlags |= volumetricFogFeatureFlagVirtualShadowMapActive;
    }
    if (inputs.surfaceClipmapActive && inputs.surfaceLightingClipmapHeightTexture != nullptr &&
        inputs.surfaceLightingClipmapIndirectTexture != nullptr && inputs.surfaceLightingClipmapSampler != nullptr) {
        featureFlags |= volumetricFogFeatureFlagSurfaceClipmapActive;
    }
    if (inputs.atmosphereTransmittanceLookupActive && inputs.atmosphereDirectTransmittanceTexture != nullptr) {
        featureFlags |= volumetricFogFeatureFlagTransmittanceLookupActive;
    }
    if (inputs.radianceCascadesActive && inputs.radianceCascadesIndirectTexture != nullptr) {
        featureFlags |= volumetricFogFeatureFlagRadianceCascadesActive;
    }
    if (inputs.auroraAmbientActive && inputs.auroraAmbientIrradianceBuffer != nullptr) {
        featureFlags |= volumetricFogFeatureFlagAuroraAmbientActive;
    }
    if (temporalHistoryValidOut) {
        featureFlags |= volumetricFogFeatureFlagTemporalHistoryValid;
    }
    if (cloudShadowActive) {
        featureFlags |= volumetricFogFeatureFlagCloudShadowActive;
    }
    if (solarEclipseActive) {
        featureFlags |= volumetricFogFeatureFlagSolarEclipseActive;
    }
    if (hierarchicalDepthActive) {
        featureFlags |= volumetricFogFeatureFlagHierarchicalDepthActive;
    }
    if (!inputs.blueNoiseFrameIndexOverride.has_value()) {
        featureFlags |= volumetricFogFeatureFlagSpatiotemporalJitterEnabled;
    }

    const glm::vec4 depthDistribution =
        buildVolumetricFogDepthDistributionParameters(volumetricFogNearPlaneMeters, volumetricFogFarPlaneMeters);
    return VolumetricFogInjectUniforms{
        .previousUnjitteredViewProjection =
            temporalHistoryValidOut ? committedHistory.unjitteredViewProjection : surfaceUniforms.viewProjection,
        .cameraDisplacementAndTemporalAlpha = {cameraDisplacementMeters, volumetricFogBaseTemporalBlendAlpha},
        .depthDistributionParameters = depthDistribution,
        .densityAndHandoffParameters = {std::clamp(inputs.densityMultiplier, 0.0f, 8.0f),
                                        volumetricFogHandoffStartMeters, volumetricFogHandoffEndMeters,
                                        volumetricFogDefaultDropletDiameterMicrometers},
        .gridDimensionsAndFrameIndex = {volumetricFogGridWidthTexels, volumetricFogGridHeightTexels,
                                        volumetricFogGridDepthSlices,
                                        inputs.blueNoiseFrameIndexOverride.value_or(rollingFrameIndex)},
        .featureFlagsAndLightCount = {featureFlags, activeLocalLightCount, inputs.hierarchicalDepthPyramidMipCount, 0U},
    };
}

[[nodiscard]] inline VolumetricFogIntegrateUniforms buildVolumetricFogIntegrateUniforms(bool active) noexcept {
    return VolumetricFogIntegrateUniforms{
        .depthDistributionParameters =
            buildVolumetricFogDepthDistributionParameters(volumetricFogNearPlaneMeters, volumetricFogFarPlaneMeters),
        .gridDimensionsAndActiveFlag = {volumetricFogGridWidthTexels, volumetricFogGridHeightTexels,
                                        volumetricFogGridDepthSlices, active ? 1U : 0U},
    };
}

[[nodiscard]] inline VolumetricFogApplyUniforms buildVolumetricFogApplyUniforms(const VolumetricFogPassInputs& inputs,
                                                                                bool active) noexcept {
    const glm::vec4 depthDistribution =
        buildVolumetricFogDepthDistributionParameters(volumetricFogNearPlaneMeters, volumetricFogFarPlaneMeters);
    const bool hasCustomViewport =
        inputs.activeSceneViewport && inputs.activeSceneViewport->w > 0 && inputs.activeSceneViewport->h > 0;
    const float viewportOriginX = hasCustomViewport ? static_cast<float>(inputs.activeSceneViewport->x) : 0.0f;
    const float viewportOriginY = hasCustomViewport ? static_cast<float>(inputs.activeSceneViewport->y) : 0.0f;
    const std::uint32_t viewportWidthPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(inputs.activeSceneViewport->w) : inputs.targetWidthPixels;
    const std::uint32_t viewportHeightPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(inputs.activeSceneViewport->h) : inputs.targetHeightPixels;
    const float cameraExposureScale =
        (inputs.unjitteredSurfaceUniforms != nullptr && inputs.unjitteredSurfaceUniforms->cameraExposureScale > 0.0f)
            ? inputs.unjitteredSurfaceUniforms->cameraExposureScale
            : 0.94f;
    const float cameraNearPlaneMeters =
        inputs.cameraFrameUniforms != nullptr ? inputs.cameraFrameUniforms->viewLookAndNearPlaneMeters.w : 0.1f;
    const float cameraFarPlaneMeters = inputs.cameraFrameUniforms != nullptr
                                           ? inputs.cameraFrameUniforms->viewRightScaledAndFarPlaneMeters.w
                                           : 100000.0f;
    const float sliceZeroCenterMeters =
        volumetricFogNearPlaneMeters *
        std::exp2(depthDistribution.z * (0.5f / static_cast<float>(volumetricFogGridDepthSlices)));
    return VolumetricFogApplyUniforms{
        .depthDistributionParameters = depthDistribution,
        .exposureAndOutputFlags = {cameraExposureScale, inputs.useLinearHdrPipeline ? 1.0f : 0.0f, active ? 1.0f : 0.0f,
                                   sliceZeroCenterMeters},
        .viewportOriginAndInverseSize = {viewportOriginX, viewportOriginY,
                                         viewportWidthPixels > 0U ? (1.0f / static_cast<float>(viewportWidthPixels))
                                                                  : 0.0f,
                                         viewportHeightPixels > 0U ? (1.0f / static_cast<float>(viewportHeightPixels))
                                                                   : 0.0f},
        .targetInverseDimensionsAndPlanes =
            {inputs.targetWidthPixels > 0U ? (1.0f / static_cast<float>(inputs.targetWidthPixels)) : 0.0f,
             inputs.targetHeightPixels > 0U ? (1.0f / static_cast<float>(inputs.targetHeightPixels)) : 0.0f,
             cameraNearPlaneMeters, cameraFarPlaneMeters},
    };
}

} // namespace derivean::render::volumetricFog
