#pragma once

struct ScreenSpaceOcclusionComputeUniforms {
    // xy = viewportOriginPixels, zw = inverseViewportSizePixels.
    float4 viewportOriginAndInverseSize;
    // xy = depthTargetSizePixels, zw = inverseDepthTargetSizePixels.
    float4 depthTargetSizeAndInverseSize;
    // x = tangentHalfHorizontalFieldOfView, y = tangentHalfVerticalFieldOfView, z = nearPlaneMeters, w = farPlaneMeters.
    float4 projectionTangentsAndPlanes;
    // x = worldRadiusMeters, y = minimumScreenRadiusPixels, z = maximumScreenRadiusPixels, w = viewportHeightPixels.
    float4 radiusAndScreenLimits;
    // x = distanceFadeStartMeters, y = distanceFadeEndMeters, z = reservedZero, w = reservedOne.
    float4 distanceFadeBoundsAndReserved;
    // xy = halfResolutionDimensionsPixels, zw = reserved.
    uint4 halfResolutionDimensions;
};

struct ScreenSpaceOcclusionFilterUniforms {
    // xy = inverseHalfResolutionSizePixels, z = distanceFadeEndMeters, w = reserved.
    float4 inverseHalfSizeAndFadeEnd;
    // xy = halfResolutionDimensionsPixels, zw = reserved.
    uint4 halfResolutionDimensions;
};
