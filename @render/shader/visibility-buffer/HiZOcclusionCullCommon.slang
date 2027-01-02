// Shared Frustum + Conservative Reversed-Z Hierarchical-Z (Hi-Z) Occlusion Culling helpers
// (Greene, Kass & Miller 1993; Uludag 2014; Haar & Aaltonen 2015; Karis et al. 2021; docs/credits.md).
// Shared across Adaptive GPU Terrain, GPU Fluid Meshlets, Band B/C GPU Terrain Meshlets, and 3D Surfels.
#pragma once

bool isBoundingSphereInsideFrustum(float4 frustumPlanes[6], float3 centerEyeRelative, float radiusMeters) {
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        const float4 plane = frustumPlanes[planeIndex];
        if (dot(plane.xyz, centerEyeRelative) + plane.w < -radiusMeters) {
            return false;
        }
    }
    return true;
}

// Conservative Reversed-Z MIN Hi-Z test against projected normalized screen bounds [minimumNormalized, maximumNormalized]
// and closest corner depth nearestReversedDepth (Reversed-Z: 1.0 = near, 0.0 = far; conservative occluder = MIN).
// Expands the screen footprint by guardBandPixels and biases depth toward the camera by depthBias to prevent false
// popping when peeking over ridges or rotating during temporal previous-frame Hi-Z reuse.
bool isProjectedBoundsOccludedByHiZ(Sampler2D hiZPyramidTexture, float4 hiZViewportOriginAndScaleNormalized,
                                    uint3 hiZDimensionsAndMipCount, float2 minimumNormalizedCoordinates,
                                    float2 maximumNormalizedCoordinates, float nearestReversedDepth,
                                    float guardBandPixels, float depthBias) {
    const uint2 hiZDimensions = max(hiZDimensionsAndMipCount.xy, uint2(1u, 1u));
    const float2 hiZExtent = float2(hiZDimensions);
    const float2 viewportOriginNormalized =
        clamp(hiZViewportOriginAndScaleNormalized.xy, float2(0.0, 0.0), float2(1.0, 1.0));
    const float2 viewportScaleNormalized = clamp(hiZViewportOriginAndScaleNormalized.zw, float2(0.0, 0.0),
                                                 float2(1.0, 1.0) - viewportOriginNormalized);
    if (viewportScaleNormalized.x <= 0.0 || viewportScaleNormalized.y <= 0.0) {
        return false;
    }
    const float2 activeViewportExtent = max(hiZExtent * viewportScaleNormalized, float2(1.0, 1.0));
    const float2 normalizedGuardBand = max(guardBandPixels, 0.0) / activeViewportExtent;
    const float2 expandedMinimum = minimumNormalizedCoordinates - normalizedGuardBand;
    const float2 expandedMaximum = maximumNormalizedCoordinates + normalizedGuardBand;

    // If the conservative footprint touches or extends outside the Hi-Z active viewport bounds, keep it visible.
    if (expandedMinimum.x < 0.0 || expandedMinimum.y < 0.0 || expandedMaximum.x > 1.0 || expandedMaximum.y > 1.0) {
        return false;
    }

    const float2 clampedMinimumCoordinates = viewportOriginNormalized + expandedMinimum * viewportScaleNormalized;
    const float2 clampedMaximumCoordinates = viewportOriginNormalized + expandedMaximum * viewportScaleNormalized;

    // Clamp strictly inside the active DRS internal viewport pixel bounds [viewportMinimumPixel, viewportMaximumPixel]
    // so Hi-Z occlusion sampling never steps into unrendered padding texels when renderScale < 1.0.
    const uint2 viewportMinimumPixel = min(uint2(round(viewportOriginNormalized * hiZExtent)), hiZDimensions - 1u);
    const uint2 viewportMaximumExclusive =
        max(uint2(round((viewportOriginNormalized + viewportScaleNormalized) * hiZExtent)), viewportMinimumPixel + 1u);
    const uint2 viewportMaximumPixel = min(viewportMaximumExclusive - 1u, hiZDimensions - 1u);

    // Exact integer-halving NPOT mip footprint mapping (W_m = max(1, W_0 >> m)): base pixel p maps to
    // min(p >> m, W_m - 1) across every odd-dimension downsample edge with zero NPOT coordinate drift.
    const uint2 minimumPixel =
        clamp(uint2(floor(clampedMinimumCoordinates * hiZExtent)), viewportMinimumPixel, viewportMaximumPixel);
    const uint2 maximumPixel =
        clamp(uint2(floor(clampedMaximumCoordinates * hiZExtent)), viewportMinimumPixel, viewportMaximumPixel);

    const uint maximumMip = max(hiZDimensionsAndMipCount.z, 1u) - 1u;
    const float spanPixels =
        max(float(maximumPixel.x - minimumPixel.x + 1u), float(maximumPixel.y - minimumPixel.y + 1u));
    uint mipLevel = min(uint(ceil(log2(max(spanPixels, 1.0)))), maximumMip);
    if (((maximumPixel.x >> mipLevel) - (minimumPixel.x >> mipLevel) > 1u) ||
        ((maximumPixel.y >> mipLevel) - (minimumPixel.y >> mipLevel) > 1u)) {
        mipLevel = min(mipLevel + 1u, maximumMip);
    }

    const uint2 mipExtent = max(hiZDimensions >> mipLevel, uint2(1u, 1u));
    const uint texelX0 = min(minimumPixel.x >> mipLevel, mipExtent.x - 1u);
    const uint texelX1 = min(maximumPixel.x >> mipLevel, mipExtent.x - 1u);
    const uint texelY0 = min(minimumPixel.y >> mipLevel, mipExtent.y - 1u);
    const uint texelY1 = min(maximumPixel.y >> mipLevel, mipExtent.y - 1u);

    const float2 inverseMipExtent = 1.0 / float2(mipExtent);
    const float mipLevelFloat = float(mipLevel);
    const float depth00 =
        hiZPyramidTexture.SampleLevel((float2(texelX0, texelY0) + 0.5) * inverseMipExtent, mipLevelFloat).r;
    const float depth10 =
        hiZPyramidTexture.SampleLevel((float2(texelX1, texelY0) + 0.5) * inverseMipExtent, mipLevelFloat).r;
    const float depth01 =
        hiZPyramidTexture.SampleLevel((float2(texelX0, texelY1) + 0.5) * inverseMipExtent, mipLevelFloat).r;
    const float depth11 =
        hiZPyramidTexture.SampleLevel((float2(texelX1, texelY1) + 0.5) * inverseMipExtent, mipLevelFloat).r;
    const float farthestOccluderDepth = min(min(depth00, depth10), min(depth01, depth11));
    if (farthestOccluderDepth <= 0.0) {
        return false;
    }
    return (nearestReversedDepth + depthBias) < farthestOccluderDepth;
}

// Conservative reversed-Z Hi-Z test against the 8 corners of an oriented bounding box in Hi-Z eye-relative space.
bool isOrientedBoxOccludedByHiZ(Sampler2D hiZPyramidTexture, float4x4 hiZViewProjection,
                                float4 hiZViewportOriginAndScaleNormalized, uint3 hiZDimensionsAndMipCount,
                                float nearPlaneMeters, float3 centerHiZEyeRelative, float3 halfAxisEast,
                                float3 halfAxisSouth, float3 axisUp, float bottomOffsetMeters, float topOffsetMeters,
                                float guardBandPixels, float depthBias) {
    const float safeNearPlaneMeters = max(nearPlaneMeters, 0.02);
    float2 minimumNormalizedCoordinates = float2(1.0, 1.0);
    float2 maximumNormalizedCoordinates = float2(0.0, 0.0);
    float nearestReversedDepth = 0.0;

    [unroll]
    for (uint cornerIndex = 0u; cornerIndex < 8u; ++cornerIndex) {
        const float eastSign = (cornerIndex & 1u) != 0u ? 1.0 : -1.0;
        const float southSign = (cornerIndex & 2u) != 0u ? 1.0 : -1.0;
        const float verticalOffset = (cornerIndex & 4u) != 0u ? topOffsetMeters : bottomOffsetMeters;
        const float3 cornerPosition =
            centerHiZEyeRelative + halfAxisEast * eastSign + halfAxisSouth * southSign + axisUp * verticalOffset;
        const float4 clipPosition = mul(hiZViewProjection, float4(cornerPosition, 1.0));
        if (clipPosition.w <= safeNearPlaneMeters) {
            return false;
        }
        const float3 normalizedDevice = clipPosition.xyz / clipPosition.w;
        const float2 screenNormalizedCoordinates =
            float2(normalizedDevice.x * 0.5 + 0.5, 0.5 - normalizedDevice.y * 0.5);
        minimumNormalizedCoordinates = min(minimumNormalizedCoordinates, screenNormalizedCoordinates);
        maximumNormalizedCoordinates = max(maximumNormalizedCoordinates, screenNormalizedCoordinates);
        nearestReversedDepth = max(nearestReversedDepth, normalizedDevice.z);
    }

    return isProjectedBoundsOccludedByHiZ(hiZPyramidTexture, hiZViewportOriginAndScaleNormalized,
                                          hiZDimensionsAndMipCount, minimumNormalizedCoordinates,
                                          maximumNormalizedCoordinates, nearestReversedDepth, guardBandPixels,
                                          depthBias);
}

// Conservative reversed-Z Hi-Z test against the 8 corners of the bounding cube [center - R, center + R] with guard band.
bool isBoundingSphereOccludedByHiZWithGuardBand(Sampler2D hiZPyramidTexture, float4x4 hiZViewProjection,
                                                float4 hiZViewportOriginAndScaleNormalized,
                                                uint3 hiZDimensionsAndMipCount, float nearPlaneMeters,
                                                float3 centerHiZEyeRelative, float radiusMeters,
                                                float guardBandPixels, float depthBias) {
    return isOrientedBoxOccludedByHiZ(hiZPyramidTexture, hiZViewProjection, hiZViewportOriginAndScaleNormalized,
                                      hiZDimensionsAndMipCount, nearPlaneMeters, centerHiZEyeRelative,
                                      float3(radiusMeters, 0.0, 0.0), float3(0.0, 0.0, radiusMeters),
                                      float3(0.0, 1.0, 0.0), -radiusMeters, radiusMeters, guardBandPixels, depthBias);
}

// Conservative reversed-Z Hi-Z test against the 8 corners of the bounding cube [center - R, center + R] in Hi-Z camera
// eye-relative space: returns true ONLY when the nearest corner depth is strictly behind the farthest Hi-Z occluder.
bool isBoundingSphereOccludedByHiZ(Sampler2D hiZPyramidTexture, float4x4 hiZViewProjection,
                                   float4 hiZViewportOriginAndScaleNormalized, uint3 hiZDimensionsAndMipCount,
                                   float nearPlaneMeters, float3 centerHiZEyeRelative, float radiusMeters) {
    return isBoundingSphereOccludedByHiZWithGuardBand(hiZPyramidTexture, hiZViewProjection,
                                                      hiZViewportOriginAndScaleNormalized, hiZDimensionsAndMipCount,
                                                      nearPlaneMeters, centerHiZEyeRelative, radiusMeters, 0.0, 2.0e-5);
}
