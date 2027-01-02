// Cohesive Radiance Cascades layout, VRAM budgeting, reprojection validation, and std140 uniform builders (316 lines).
#pragma once

#include "radiance-cascades/constant/RadianceCascadesConstants.hpp"
#include "radiance-cascades/schema/RadianceCascadesPassInputs.hpp"
#include "radiance-cascades/schema/RadianceCascadesUniforms.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::radianceCascades {

// Fixed DRS-invariant texture geometry derived strictly from native backing target dimensions.
struct RadianceCascadesBackingLayout {
    std::uint32_t backingWidthPixels = 0U;
    std::uint32_t backingHeightPixels = 0U;
    std::uint32_t sceneProxyWidthPixels = 0U;
    std::uint32_t sceneProxyHeightPixels = 0U;
    std::uint32_t baseProbeGridWidth = 0U;
    std::uint32_t baseProbeGridHeight = 0U;
    std::uint32_t cascadeAtlasWidthPixels = 0U;
    std::uint32_t cascadeAtlasHeightPixels = 0U;
    std::uint32_t resolveWidthPixels = 0U;
    std::uint32_t resolveHeightPixels = 0U;
};

[[nodiscard]] constexpr std::uint32_t roundUpMultiple(std::uint32_t value, std::uint32_t alignment) noexcept {
    return ((value + alignment - 1U) / alignment) * alignment;
}

[[nodiscard]] constexpr std::uint32_t computeDispatchGroupCount(std::uint32_t extent,
                                                                std::uint32_t groupSize) noexcept {
    return (extent + groupSize - 1U) / groupSize;
}

[[nodiscard]] constexpr RadianceCascadesBackingLayout computeRadianceCascadesBackingLayout(
    std::uint32_t backingWidthPixels, std::uint32_t backingHeightPixels) noexcept {
    if (backingWidthPixels == 0U || backingHeightPixels == 0U) {
        return {};
    }
    const std::uint32_t halfWidthPixels = (backingWidthPixels + 1U) / 2U;
    const std::uint32_t halfHeightPixels = (backingHeightPixels + 1U) / 2U;
    const std::uint32_t sceneProxyWidthPixels =
        std::clamp(roundUpMultiple(halfWidthPixels, 8U), 16U, radianceSceneProxyMaximumWidthPixels);
    const std::uint32_t sceneProxyHeightPixels =
        std::clamp(roundUpMultiple(halfHeightPixels, 8U), 16U, radianceSceneProxyMaximumHeightPixels);

    const std::uint32_t desiredBaseProbesX = (backingWidthPixels + radianceCascadeTargetBaseProbeSpacingPixels - 1U) /
                                             radianceCascadeTargetBaseProbeSpacingPixels;
    const std::uint32_t desiredBaseProbesY = (backingHeightPixels + radianceCascadeTargetBaseProbeSpacingPixels - 1U) /
                                             radianceCascadeTargetBaseProbeSpacingPixels;
    const std::uint32_t baseProbeGridWidth =
        std::clamp(roundUpMultiple(desiredBaseProbesX, radianceCascadeProbeGridAlignment),
                   radianceCascadeMinimumBaseProbesX, radianceCascadeMaximumBaseProbesX);
    const std::uint32_t baseProbeGridHeight =
        std::clamp(roundUpMultiple(desiredBaseProbesY, radianceCascadeProbeGridAlignment),
                   radianceCascadeMinimumBaseProbesY, radianceCascadeMaximumBaseProbesY);

    const std::uint64_t backingPixelCount =
        static_cast<std::uint64_t>(backingWidthPixels) * static_cast<std::uint64_t>(backingHeightPixels);
    const bool useFullResolutionResolve = backingPixelCount <= radianceResolveFullResolutionPixelBudget;
    const std::uint32_t resolveWidthPixels = useFullResolutionResolve
                                                 ? backingWidthPixels
                                                 : std::min(halfWidthPixels, radianceResolveMaximumScaledWidthPixels);
    const std::uint32_t resolveHeightPixels =
        useFullResolutionResolve ? backingHeightPixels
                                 : std::min(halfHeightPixels, radianceResolveMaximumScaledHeightPixels);

    return RadianceCascadesBackingLayout{
        .backingWidthPixels = backingWidthPixels,
        .backingHeightPixels = backingHeightPixels,
        .sceneProxyWidthPixels = sceneProxyWidthPixels,
        .sceneProxyHeightPixels = sceneProxyHeightPixels,
        .baseProbeGridWidth = baseProbeGridWidth,
        .baseProbeGridHeight = baseProbeGridHeight,
        .cascadeAtlasWidthPixels = baseProbeGridWidth * radianceCascadeBaseAngularDimension,
        .cascadeAtlasHeightPixels = baseProbeGridHeight * radianceCascadeBaseAngularDimension,
        .resolveWidthPixels = std::max(resolveWidthPixels, 1U),
        .resolveHeightPixels = std::max(resolveHeightPixels, 1U),
    };
}

[[nodiscard]] constexpr std::size_t computeMipChainBytes(std::uint32_t baseWidthPixels, std::uint32_t baseHeightPixels,
                                                         std::uint32_t mipCount, std::size_t bytesPerTexel) noexcept {
    std::size_t totalBytes = 0U;
    std::uint32_t mipWidth = baseWidthPixels;
    std::uint32_t mipHeight = baseHeightPixels;
    for (std::uint32_t mipIndex = 0U; mipIndex < mipCount; ++mipIndex) {
        totalBytes += static_cast<std::size_t>(mipWidth) * static_cast<std::size_t>(mipHeight) * bytesPerTexel;
        mipWidth = std::max(mipWidth / 2U, 1U);
        mipHeight = std::max(mipHeight / 2U, 1U);
    }
    return totalBytes;
}

[[nodiscard]] constexpr std::size_t computeRadianceCascadesAllocatedBytes(
    const RadianceCascadesBackingLayout& layout) noexcept {
    if (layout.backingWidthPixels == 0U || layout.backingHeightPixels == 0U) {
        return 0U;
    }
    const std::size_t radiancePyramidBytes =
        computeMipChainBytes(layout.sceneProxyWidthPixels, layout.sceneProxyHeightPixels, radianceSceneProxyMipCount,
                             radianceColorBytesPerTexel);
    const std::size_t depthPyramidBytes =
        computeMipChainBytes(layout.sceneProxyWidthPixels, layout.sceneProxyHeightPixels, radianceSceneProxyMipCount,
                             radianceDepthBytesPerTexel);
    const std::size_t dualCascadeAtlasBytes = 2U * static_cast<std::size_t>(layout.cascadeAtlasWidthPixels) *
                                              static_cast<std::size_t>(layout.cascadeAtlasHeightPixels) *
                                              radianceColorBytesPerTexel;
    const std::size_t resolvedIrradianceBytes = static_cast<std::size_t>(layout.resolveWidthPixels) *
                                                static_cast<std::size_t>(layout.resolveHeightPixels) *
                                                radianceColorBytesPerTexel;
    return radiancePyramidBytes + depthPyramidBytes + dualCascadeAtlasBytes + resolvedIrradianceBytes;
}

[[nodiscard]] inline bool isPreviousSceneColorReusable(const RadianceCascadesPreviousFrameHistory& history,
                                                       const RadianceCascadesPassInputs& inputs,
                                                       std::uint32_t targetWidthPixels,
                                                       std::uint32_t targetHeightPixels) noexcept {
    if (inputs.previousSceneColorTexture == nullptr) {
        return false;
    }
    if (inputs.treatSceneColorAsCurrentFrameDirect) {
        return true;
    }
    const bool textureAndGeometryMatch =
        history.hasCommittedFrame && history.previousRadianceTexture == inputs.previousSceneColorTexture &&
        history.previousBackingDimensionsPixels == glm::uvec2{targetWidthPixels, targetHeightPixels} &&
        history.previousViewportRectPixels.z > 0U && history.previousViewportRectPixels.w > 0U;
    if (!textureAndGeometryMatch || !history.committedIdentity.initialized ||
        !history.committedIdentity.matchesChartFrame(inputs.frameIdentity) ||
        history.committedIdentity.liveOverlayRevision != inputs.frameIdentity.liveOverlayRevision) {
        return false;
    }
    const float translationMeters = glm::length(inputs.currentEyeProjectedMeters - history.previousEyeMeters);
    const float forwardCosine = glm::dot(inputs.currentCameraLookUnit, history.previousLookUnit);
    const float lateralCosine = glm::dot(inputs.currentCameraRightUnit, history.previousRightUnit);
    const float sunDirectionDelta = glm::length(glm::vec3(inputs.localSunDirectionAndIrradiance) -
                                                glm::vec3(history.previousSunDirectionAndIrradiance));
    const float solarIrradianceDelta =
        std::abs(inputs.localSunDirectionAndIrradiance.w - history.previousSunDirectionAndIrradiance.w);
    const float atmosphereDelta = std::abs(inputs.atmospherePressureScale - history.previousAtmospherePressureScale);
    return translationMeters <= maximumRadianceReprojectionEyeJumpMeters &&
           forwardCosine >= minimumRadianceReprojectionOrientationCosine &&
           lateralCosine >= minimumRadianceReprojectionOrientationCosine && sunDirectionDelta <= 0.08f &&
           solarIrradianceDelta <= 0.10f && atmosphereDelta <= 0.05f;
}

[[nodiscard]] inline RadianceCascadesStepUniforms buildRadianceCascadeStepUniforms(
    const RadianceCascadesBackingLayout& layout, std::uint32_t cascadeIndex) noexcept {
    const std::uint32_t probeGridWidth = std::max(layout.baseProbeGridWidth >> cascadeIndex, 1U);
    const std::uint32_t probeGridHeight = std::max(layout.baseProbeGridHeight >> cascadeIndex, 1U);
    const std::uint32_t angularDimension = radianceCascadeBaseAngularDimension << cascadeIndex;
    const std::uint32_t upperCascadeIndex = std::min(cascadeIndex + 1U, radianceCascadeCount - 1U);
    const std::uint32_t upperProbeGridWidth = std::max(layout.baseProbeGridWidth >> upperCascadeIndex, 1U);
    const std::uint32_t upperProbeGridHeight = std::max(layout.baseProbeGridHeight >> upperCascadeIndex, 1U);

    // Geometric interval partition matching Penumbra Theorem 4x angular branching:
    //   c = 0: [0.05, 2.00] m
    //   c = 1: [2.00, 9.80] m
    //   c = 2: [9.80, 41.00] m
    //   c = 3: [41.00, 165.80] m
    float intervalStartMeters = defaultRadianceCascadeIntervalStartMeters;
    float intervalSpanMeters = defaultRadianceCascadeBaseIntervalSpanMeters;
    for (std::uint32_t step = 0U; step < cascadeIndex; ++step) {
        intervalStartMeters += intervalSpanMeters;
        intervalSpanMeters *= defaultRadianceCascadeGeometricIntervalFactor;
    }
    return RadianceCascadesStepUniforms{
        .cascadeIndexAndGridDimensions = {cascadeIndex, probeGridWidth, probeGridHeight, angularDimension},
        .intervalBoundsAndUpperGrid =
            {
                intervalStartMeters,
                intervalStartMeters + intervalSpanMeters,
                static_cast<float>(upperProbeGridWidth),
                static_cast<float>(upperProbeGridHeight),
            },
    };
}

[[nodiscard]] inline RadianceCascadesFrameUniforms buildRadianceCascadesFrameUniforms(
    const RadianceCascadesBackingLayout& layout, const RadianceCascadesPreviousFrameHistory& previousHistory,
    const RadianceCascadesPassInputs& inputs, bool previousColorReusable) noexcept {
    const auto& cameraFrame = *inputs.cameraFrameUniforms;
    const std::uint32_t backingWidthPixels = std::max(cameraFrame.targetAndViewportDimensions.x, 1U);
    const std::uint32_t backingHeightPixels = std::max(cameraFrame.targetAndViewportDimensions.y, 1U);
    const std::uint32_t viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    const std::uint32_t viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    const std::uint32_t viewportWidthPixels = std::max(cameraFrame.viewportExtentAndReserved.x, 1U);
    const std::uint32_t viewportHeightPixels = std::max(cameraFrame.viewportExtentAndReserved.y, 1U);

    const bool hierarchicalDepthActive =
        inputs.hierarchicalDepthPyramidTexture != nullptr && inputs.hierarchicalDepthPyramidMipCount > 0U;
    const bool surfaceClipmapActive = inputs.surfaceClipmapHeightRadianceTexture != nullptr &&
                                      inputs.surfaceClipmapSampler != nullptr &&
                                      inputs.surfaceClipmapUniforms != nullptr;
    const bool reprojectPreviousColor = previousColorReusable && !inputs.treatSceneColorAsCurrentFrameDirect;

    std::uint32_t featureFlags = 0U;
    if (previousColorReusable) {
        featureFlags |= radianceCascadeFlagPreviousSceneColorValid;
    }
    if (reprojectPreviousColor) {
        featureFlags |= radianceCascadeFlagReprojectPreviousColor;
    }
    if (surfaceClipmapActive) {
        featureFlags |= radianceCascadeFlagSurfaceClipmapActive;
    }
    if (hierarchicalDepthActive) {
        featureFlags |= radianceCascadeFlagHierarchicalDepthActive;
    }
    if (inputs.enableSkyDomeEmission) {
        featureFlags |= radianceCascadeFlagIncludeSkyDomeEmission;
    }

    // Active resolve sub-rectangle with 1-texel clamped border so hardware linear filtering at DRS edges never bleeds.
    const std::uint32_t resolveMinimumX = static_cast<std::uint32_t>(
        (static_cast<std::uint64_t>(viewportOriginX) * layout.resolveWidthPixels) / backingWidthPixels);
    const std::uint32_t resolveMinimumY = static_cast<std::uint32_t>(
        (static_cast<std::uint64_t>(viewportOriginY) * layout.resolveHeightPixels) / backingHeightPixels);
    const std::uint32_t resolveEndX = static_cast<std::uint32_t>(
        (static_cast<std::uint64_t>(viewportOriginX + viewportWidthPixels) * layout.resolveWidthPixels +
         backingWidthPixels - 1U) /
        backingWidthPixels);
    const std::uint32_t resolveEndY = static_cast<std::uint32_t>(
        (static_cast<std::uint64_t>(viewportOriginY + viewportHeightPixels) * layout.resolveHeightPixels +
         backingHeightPixels - 1U) /
        backingHeightPixels);
    const std::uint32_t paddedOriginX = resolveMinimumX > 0U ? (resolveMinimumX - 1U) : 0U;
    const std::uint32_t paddedOriginY = resolveMinimumY > 0U ? (resolveMinimumY - 1U) : 0U;
    const std::uint32_t paddedEndX = std::min(resolveEndX + 1U, layout.resolveWidthPixels);
    const std::uint32_t paddedEndY = std::min(resolveEndY + 1U, layout.resolveHeightPixels);

    RadianceCascadesFrameUniforms uniforms{};
    uniforms.currentViewProjection = inputs.currentViewProjection;
    uniforms.previousViewProjection =
        reprojectPreviousColor ? previousHistory.previousViewProjectionMatrix : inputs.currentViewProjection;
    uniforms.eyeDeltaAndBounceDamping = {
        reprojectPreviousColor ? (inputs.currentEyeProjectedMeters - previousHistory.previousEyeMeters)
                               : glm::vec3{0.0f, 0.0f, 0.0f},
        inputs.treatSceneColorAsCurrentFrameDirect ? 1.0f : defaultRadianceCascadePreviousBounceDamping,
    };
    uniforms.eyeMetersAndPlanetRadius = {inputs.currentEyeProjectedMeters, std::max(inputs.planetRadiusMeters, 1.0f)};
    uniforms.localSunDirectionAndIrradiance = inputs.localSunDirectionAndIrradiance;
    uniforms.ambientMoltenSkinParameters = inputs.ambientMoltenSkinParameters;
    uniforms.radianceGainAndFadeParameters = {
        std::max(inputs.indirectGain, 0.0f),
        defaultRadianceCascadeMaximumSampleLuminance,
        defaultRadianceCascadeFadeStartMeters,
        defaultRadianceCascadeFadeEndMeters,
    };
    uniforms.sceneProxyAndAtlasDimensions = {
        layout.sceneProxyWidthPixels,
        layout.sceneProxyHeightPixels,
        layout.cascadeAtlasWidthPixels,
        layout.cascadeAtlasHeightPixels,
    };
    uniforms.baseProbeAndResolveDimensions = {
        layout.baseProbeGridWidth,
        layout.baseProbeGridHeight,
        layout.resolveWidthPixels,
        layout.resolveHeightPixels,
    };
    uniforms.featureFlagsAndHierarchyCounts = {
        featureFlags,
        radianceSceneProxyMipCount,
        hierarchicalDepthActive ? std::min(inputs.hierarchicalDepthPyramidMipCount - 1U, 3U) : 0U,
        radianceCascadeCount,
    };
    uniforms.resolveDispatchBounds = {
        paddedOriginX,
        paddedOriginY,
        std::max(paddedEndX - paddedOriginX, 1U),
        std::max(paddedEndY - paddedOriginY, 1U),
    };
    if (surfaceClipmapActive) {
        uniforms.surfaceClipmap = *inputs.surfaceClipmapUniforms;
    }

    const std::uint32_t sourceBackingWidth =
        reprojectPreviousColor ? std::max(previousHistory.previousBackingDimensionsPixels.x, 1U) : backingWidthPixels;
    const std::uint32_t sourceBackingHeight =
        reprojectPreviousColor ? std::max(previousHistory.previousBackingDimensionsPixels.y, 1U) : backingHeightPixels;
    const std::uint32_t sourceOriginX =
        reprojectPreviousColor ? previousHistory.previousViewportRectPixels.x : viewportOriginX;
    const std::uint32_t sourceOriginY =
        reprojectPreviousColor ? previousHistory.previousViewportRectPixels.y : viewportOriginY;
    const std::uint32_t sourceExtentX =
        reprojectPreviousColor ? previousHistory.previousViewportRectPixels.z : viewportWidthPixels;
    const std::uint32_t sourceExtentY =
        reprojectPreviousColor ? previousHistory.previousViewportRectPixels.w : viewportHeightPixels;

    const float inverseSourceWidth = 1.0f / static_cast<float>(sourceBackingWidth);
    const float inverseSourceHeight = 1.0f / static_cast<float>(sourceBackingHeight);
    const float minimumBoundX = (static_cast<float>(sourceOriginX) + 0.5f) * inverseSourceWidth;
    const float minimumBoundY = (static_cast<float>(sourceOriginY) + 0.5f) * inverseSourceHeight;
    const float maximumBoundX = (static_cast<float>(sourceOriginX + sourceExtentX) - 0.5f) * inverseSourceWidth;
    const float maximumBoundY = (static_cast<float>(sourceOriginY + sourceExtentY) - 0.5f) * inverseSourceHeight;
    uniforms.previousViewportOriginAndExtentCoordinate = {
        static_cast<float>(sourceOriginX) * inverseSourceWidth,
        static_cast<float>(sourceOriginY) * inverseSourceHeight,
        static_cast<float>(sourceExtentX) * inverseSourceWidth,
        static_cast<float>(sourceExtentY) * inverseSourceHeight,
    };
    uniforms.previousColorBoundsTextureCoordinate = {
        std::min(minimumBoundX, maximumBoundX),
        std::min(minimumBoundY, maximumBoundY),
        std::max(minimumBoundX, maximumBoundX),
        std::max(minimumBoundY, maximumBoundY),
    };
    return uniforms;
}

} // namespace derivean::render::radianceCascades
