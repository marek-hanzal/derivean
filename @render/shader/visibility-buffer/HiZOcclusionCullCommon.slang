// Shared Frustum + Conservative Reversed-Z Hierarchical-Z (Hi-Z) Occlusion Culling helpers
// (Greene, Kass & Miller 1993; Haar & Aaltonen 2015; docs/credits.md).
// Shared across #617 Band B/C GPU Terrain Meshlets, GPU Fluid Meshlets, and #616 3D Surfels.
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

// Conservative reversed-Z Hi-Z test against the 8 corners of the bounding cube [center - R, center + R] in Hi-Z camera
// eye-relative space: returns true ONLY when the nearest corner depth is strictly behind the farthest Hi-Z occluder.
bool isBoundingSphereOccludedByHiZ(Sampler2D hiZPyramidTexture, float4x4 hiZViewProjection,
                                   float4 hiZViewportOriginAndScaleUv, uint3 hiZDimensionsAndMipCount,
                                   float nearPlaneMeters, float3 centerHiZEyeRelative, float radiusMeters) {
    const float safeNearPlaneMeters = max(nearPlaneMeters, 0.02);
    float2 minimumUv = float2(1.0, 1.0);
    float2 maximumUv = float2(0.0, 0.0);
    float nearestReversedDepth = 0.0;

    [unroll]
    for (uint cornerIndex = 0u; cornerIndex < 8u; ++cornerIndex) {
        const float3 cornerOffset = float3(
            (cornerIndex & 1u) != 0u ? radiusMeters : -radiusMeters,
            (cornerIndex & 2u) != 0u ? radiusMeters : -radiusMeters,
            (cornerIndex & 4u) != 0u ? radiusMeters : -radiusMeters);
        const float4 clipPosition = mul(hiZViewProjection, float4(centerHiZEyeRelative + cornerOffset, 1.0));
        if (clipPosition.w <= safeNearPlaneMeters) {
            return false;
        }
        const float3 normalizedDevice = clipPosition.xyz / clipPosition.w;
        const float2 screenUv = float2(normalizedDevice.x * 0.5 + 0.5, 0.5 - normalizedDevice.y * 0.5);
        minimumUv = min(minimumUv, screenUv);
        maximumUv = max(maximumUv, screenUv);
        nearestReversedDepth = max(nearestReversedDepth, normalizedDevice.z);
    }

    // If the bounding box falls outside the previous frame's viewport bounds, conservatively keep it visible.
    if (minimumUv.x < 0.0 || minimumUv.y < 0.0 || maximumUv.x > 1.0 || maximumUv.y > 1.0) {
        return false;
    }

    const float2 clampedMinimumUv = clamp(
        hiZViewportOriginAndScaleUv.xy + minimumUv * hiZViewportOriginAndScaleUv.zw, float2(0.0, 0.0), float2(1.0, 1.0));
    const float2 clampedMaximumUv = clamp(
        hiZViewportOriginAndScaleUv.xy + maximumUv * hiZViewportOriginAndScaleUv.zw, float2(0.0, 0.0), float2(1.0, 1.0));

    const float2 hiZExtent = float2(float(max(hiZDimensionsAndMipCount.x, 1u)),
                                    float(max(hiZDimensionsAndMipCount.y, 1u)));
    const float2 footprintPixels = max((clampedMaximumUv - clampedMinimumUv) * hiZExtent, float2(1.0, 1.0));
    const float maximumMip = float(max(hiZDimensionsAndMipCount.z, 1u) - 1u);
    const float mipLevel = clamp(ceil(log2(max(footprintPixels.x, footprintPixels.y))), 0.0, maximumMip);

    const float depth00 = hiZPyramidTexture.SampleLevel(float2(clampedMinimumUv.x, clampedMinimumUv.y), mipLevel).r;
    const float depth10 = hiZPyramidTexture.SampleLevel(float2(clampedMaximumUv.x, clampedMinimumUv.y), mipLevel).r;
    const float depth01 = hiZPyramidTexture.SampleLevel(float2(clampedMinimumUv.x, clampedMaximumUv.y), mipLevel).r;
    const float depth11 = hiZPyramidTexture.SampleLevel(float2(clampedMaximumUv.x, clampedMaximumUv.y), mipLevel).r;
    const float farthestOccluderDepth = min(min(depth00, depth10), min(depth01, depth11));
    return (nearestReversedDepth + 2.0e-5) < farthestOccluderDepth;
}
