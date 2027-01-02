#pragma once

#include "visibility-bitmask-occlusion/constant/VisibilityBitmaskOcclusionConstants.hpp"
#include "visibility-bitmask-occlusion/schema/VisibilityBitmaskOcclusionPassInputs.hpp"
#include "visibility-bitmask-occlusion/schema/VisibilityBitmaskOcclusionUniforms.hpp"

#include <algorithm>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::render::visibilityBitmaskOcclusion {

[[nodiscard]] constexpr std::uint32_t computeVisibilityBitmaskGroupCount(std::uint32_t extentPixels) noexcept {
    return (extentPixels + visibilityBitmaskComputeThreadGroupSize - 1U) / visibilityBitmaskComputeThreadGroupSize;
}

[[nodiscard]] inline bool isPreviousSceneColorReusable(const VisibilityBitmaskPreviousFrameHistory& previousHistory,
                                                       const VisibilityBitmaskOcclusionPassInputs& inputs,
                                                       std::uint32_t targetWidthPixels,
                                                       std::uint32_t targetHeightPixels) noexcept {
    if (!previousHistory.valid || inputs.previousSceneColorTexture == nullptr ||
        previousHistory.sceneColorTexture != inputs.previousSceneColorTexture) {
        return false;
    }
    if (previousHistory.backingWidthPixels != targetWidthPixels ||
        previousHistory.backingHeightPixels != targetHeightPixels || previousHistory.viewportWidthPixels == 0U ||
        previousHistory.viewportHeightPixels == 0U) {
        return false;
    }
    if (!previousHistory.frameIdentity.initialized ||
        !previousHistory.frameIdentity.matchesChartFrame(inputs.frameIdentity) ||
        previousHistory.frameIdentity.liveOverlayRevision != inputs.frameIdentity.liveOverlayRevision) {
        return false;
    }
    const float eyeDisplacementMeters =
        glm::length(inputs.currentEyeProjectedMeters - previousHistory.eyeProjectedMeters);
    if (eyeDisplacementMeters > maximumPreviousColorReprojectionEyeJumpMeters) {
        return false;
    }
    const float lookAlignment = glm::dot(inputs.currentCameraLookUnit, previousHistory.cameraLookUnit);
    const float rightAlignment = glm::dot(inputs.currentCameraRightUnit, previousHistory.cameraRightUnit);
    return lookAlignment >= minimumPreviousColorReprojectionOrientationCosine &&
           rightAlignment >= minimumPreviousColorReprojectionOrientationCosine;
}

[[nodiscard]] inline VisibilityBitmaskOcclusionUniforms buildVisibilityBitmaskOcclusionUniforms(
    const VisibilityBitmaskPreviousFrameHistory& previousHistory, const VisibilityBitmaskOcclusionPassInputs& inputs,
    bool previousColorReusable, std::uint32_t temporalFrameIndex) noexcept {
    const bool hierarchicalDepthActive =
        inputs.hierarchicalDepthPyramidTexture != nullptr && inputs.hierarchicalDepthPyramidMipCount > 0U;
    const std::uint32_t maximumHierarchicalDepthMipLevel =
        hierarchicalDepthActive ? std::min(inputs.hierarchicalDepthPyramidMipCount - 1U, 3U) : 0U;
    std::uint32_t featureFlags = 0U;
    if (hierarchicalDepthActive) {
        featureFlags |= visibilityBitmaskFlagHierarchicalDepthActive;
    }
    if (previousColorReusable) {
        featureFlags |= visibilityBitmaskFlagPreviousColorValid;
    }
    if (inputs.enableMicroBounce) {
        featureFlags |= visibilityBitmaskFlagMicroBounceEnabled;
    }

    VisibilityBitmaskOcclusionUniforms uniforms{};
    uniforms.eyeDeltaAndWorldRadiusMeters = {0.0f, 0.0f, 0.0f, defaultVisibilityBitmaskWorldRadiusMeters};
    uniforms.thicknessAndBounceParameters = {
        defaultVisibilityBitmaskBaseThicknessMeters,
        defaultVisibilityBitmaskThicknessDepthScale,
        inputs.enableMicroBounce ? defaultVisibilityBitmaskMicroBounceIntensity : 0.0f,
        defaultVisibilityBitmaskMaximumBounceLuminance,
    };
    uniforms.fadeAndScreenRadiusParameters = {
        defaultVisibilityBitmaskFadeStartMeters,
        defaultVisibilityBitmaskFadeEndMeters,
        defaultVisibilityBitmaskMinimumScreenRadiusPixels,
        defaultVisibilityBitmaskMaximumScreenRadiusHeightFraction,
    };
    uniforms.flagsAndHierarchyInfo = {featureFlags, maximumHierarchicalDepthMipLevel, temporalFrameIndex, 0U};

    if (previousColorReusable) {
        const float inverseBackingWidth = 1.0f / static_cast<float>(std::max(previousHistory.backingWidthPixels, 1U));
        const float inverseBackingHeight = 1.0f / static_cast<float>(std::max(previousHistory.backingHeightPixels, 1U));
        const float originCoordinateX = static_cast<float>(previousHistory.viewportOriginX) * inverseBackingWidth;
        const float originCoordinateY = static_cast<float>(previousHistory.viewportOriginY) * inverseBackingHeight;
        const float extentCoordinateX = static_cast<float>(previousHistory.viewportWidthPixels) * inverseBackingWidth;
        const float extentCoordinateY = static_cast<float>(previousHistory.viewportHeightPixels) * inverseBackingHeight;
        const float minimumCenterCoordinateX =
            (static_cast<float>(previousHistory.viewportOriginX) + 0.5f) * inverseBackingWidth;
        const float minimumCenterCoordinateY =
            (static_cast<float>(previousHistory.viewportOriginY) + 0.5f) * inverseBackingHeight;
        const float maximumCenterCoordinateX =
            (static_cast<float>(previousHistory.viewportOriginX + previousHistory.viewportWidthPixels) - 0.5f) *
            inverseBackingWidth;
        const float maximumCenterCoordinateY =
            (static_cast<float>(previousHistory.viewportOriginY + previousHistory.viewportHeightPixels) - 0.5f) *
            inverseBackingHeight;
        uniforms.previousViewProjection = previousHistory.viewProjection;
        uniforms.eyeDeltaAndWorldRadiusMeters = {
            inputs.currentEyeProjectedMeters - previousHistory.eyeProjectedMeters,
            defaultVisibilityBitmaskWorldRadiusMeters,
        };
        uniforms.previousViewportOriginAndExtentCoordinate = {
            originCoordinateX,
            originCoordinateY,
            extentCoordinateX,
            extentCoordinateY,
        };
        uniforms.previousColorBoundsTextureCoordinate = {
            std::min(minimumCenterCoordinateX, maximumCenterCoordinateX),
            std::min(minimumCenterCoordinateY, maximumCenterCoordinateY),
            std::max(minimumCenterCoordinateX, maximumCenterCoordinateX),
            std::max(minimumCenterCoordinateY, maximumCenterCoordinateY),
        };
    }
    return uniforms;
}

[[nodiscard]] inline VisibilityBitmaskFilterUniforms buildDefaultVisibilityBitmaskFilterUniforms() noexcept {
    return VisibilityBitmaskFilterUniforms{
        .bilateralParameters =
            {
                defaultVisibilityBitmaskFilterRelativeDepthThreshold,
                defaultVisibilityBitmaskFilterMinimumDepthThresholdMeters,
                defaultVisibilityBitmaskFilterStrength,
                0.0f,
            },
    };
}

} // namespace derivean::render::visibilityBitmaskOcclusion
