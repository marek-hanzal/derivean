// Shared uniform layout and Bayer 2x2 dispersed-dot coordinate helpers for temporal volumetric sky & cloud rendering.
// References: Bayer (1973); Schneider (2017, 2023 Nubis); Salvi (2016) (docs/credits.md).
#pragma once

struct VolumetricCloudTemporalUniforms {
    // x = fullLayerWidthPixels, y = fullLayerHeightPixels, z = subgridWidthPixels, w = subgridHeightPixels.
    uint4 layerAndQuarterDimensions;
    // x = bayerOffsetX [0..1], y = bayerOffsetY [0..1], z = fullResolutionBootstrapFlag (0 or 1), w = frameIndex.
    uint4 bayerOffsetBootstrapAndFrameIndex;
    // x = horizonScissorHeightPixels, y = temporalHistoryValidFlag (0 or 1), z = reprojectionBlendWeight,
    // w = staticPreserveGate (1.0 on stationary unchanged scene, 0.0 when moving/drifting/advecting).
    float4 scissorHistoryAndBlendParameters;
    // Previous frame world-space sky camera basis for parallax-aware temporal ray reprojection:
    // look.w = currentCloudWindDriftSeconds, right.w = deltaWindDriftAngleRadians,
    // up.w = enableTemporalStepJitterFlag (> 0.5 during motion/dynamic evolution), observer.w = reserved.
    float4 previousWorldLookAndReserved;
    float4 previousWorldRightAndReserved;
    float4 previousWorldUpAndReserved;
    float4 previousObserverPositionMetersAndReserved;
};

static const float volumetricCloudParallaxDistanceScaleMeters = 260000.0;

float3 reconstructSkyWorldRayFromPixelCenter(
    float2 pixelCoordinate, float2 layerDimensions, float3 worldLook, float3 worldRight, float3 worldUp
) {
    const float2 normalizedTextureCoordinate = (pixelCoordinate + float2(0.5, 0.5)) / max(layerDimensions, float2(1.0, 1.0));
    const float normalizedDeviceX = normalizedTextureCoordinate.x * 2.0 - 1.0;
    const float normalizedDeviceY = 1.0 - normalizedTextureCoordinate.y * 2.0;
    return worldLook + worldRight * normalizedDeviceX + worldUp * normalizedDeviceY;
}
