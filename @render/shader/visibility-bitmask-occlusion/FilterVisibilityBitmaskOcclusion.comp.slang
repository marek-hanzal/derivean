// Full-resolution 2x2-quad-per-thread depth-guided 4-tap joint bilateral upsample for half-resolution Visibility
// Bitmask AO & 1-Bounce Micro-Bounce (2.0 KiB groupshared SRAM, 4x fewer threadgroups than full-res dispatch),
// strictly respecting the active DRS internal viewport.
// References: Kopf et al. (2007) Joint Bilateral Upsampling; Tomasi & Manduchi (1998); Therrien et al. (2023).
#include "visibility-bitmask-occlusion/VisibilityBitmaskOcclusionCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
Sampler2D rawOcclusionAndBounceTexture : register(t0, space0) : register(s0, space0);
ByteAddressBuffer visibilityDepthBuffer : register(t1, space0);
WTexture2D<float4> filteredOcclusionAndBounceTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<VisibilityBitmaskFilterUniforms> filterUniforms : register(b1, space2);
#else
// SDL Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<VisibilityBitmaskFilterUniforms> filterUniforms;
[[vk::binding(0, 0)]] Sampler2D rawOcclusionAndBounceTexture;
[[vk::binding(1, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(0, 1)]] WTexture2D<float4> filteredOcclusionAndBounceTexture;
#endif

static const uint filterSharedHalfTileExtent = 10u;
static const uint filterSharedHalfTileSampleCount = 100u;

groupshared float4 sharedHalfOcclusionAndBounce[filterSharedHalfTileSampleCount];
groupshared float sharedHalfLinearDepthMeters[filterSharedHalfTileSampleCount];

uint loadFilterVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

void populateHalfResolutionSharedSample(uint sharedLinearIndex, int2 groupHalfOrigin, uint halfViewportWidthPixels,
                                 uint halfViewportHeightPixels, uint viewportOriginX, uint viewportOriginY,
                                 uint maximumViewportPixelX, uint maximumViewportPixelY, uint targetWidthPixels,
                                 float2 inverseHalfBackingSize, float nearPlaneMeters, float farPlaneMeters) {
    const uint localTileX = sharedLinearIndex % filterSharedHalfTileExtent;
    const uint localTileY = sharedLinearIndex / filterSharedHalfTileExtent;
    const int halfX = clamp(groupHalfOrigin.x + int(localTileX) - 1, 0, int(max(halfViewportWidthPixels, 1u) - 1u));
    const int halfY = clamp(groupHalfOrigin.y + int(localTileY) - 1, 0, int(max(halfViewportHeightPixels, 1u) - 1u));
    const uint representativeFullX = min(viewportOriginX + uint(halfX) * 2u, maximumViewportPixelX);
    const uint representativeFullY = min(viewportOriginY + uint(halfY) * 2u, maximumViewportPixelY);
    const uint representativeDepthBits =
        loadFilterVisibilityDepthBits(representativeFullY * targetWidthPixels + representativeFullX);
    if (representativeDepthBits == 0u) {
        sharedHalfOcclusionAndBounce[sharedLinearIndex] = float4(0.0, 0.0, 0.0, 1.0);
        sharedHalfLinearDepthMeters[sharedLinearIndex] = -1.0;
        return;
    }
    const float2 halfSampleCoordinate =
        (float2(float(halfX), float(halfY)) + float2(0.5, 0.5)) * inverseHalfBackingSize;
    sharedHalfOcclusionAndBounce[sharedLinearIndex] =
        rawOcclusionAndBounceTexture.SampleLevel(halfSampleCoordinate, 0.0);
    sharedHalfLinearDepthMeters[sharedLinearIndex] =
        convertVisibilityDepthToLinearMeters(asfloat(representativeDepthBits), nearPlaneMeters, farPlaneMeters);
}

float4 evaluateFourTapBilateralUpsample(float centerLinearDepthMeters, float relativeDepthThreshold,
                                        float minimumDepthThresholdMeters, float4 sampleCenter, float depthCenter,
                                        float4 sampleHorizontal, float depthHorizontal, float4 sampleVertical,
                                        float depthVertical, float4 sampleDiagonal, float depthDiagonal) {
    if (centerLinearDepthMeters <= 0.0) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }
    const float inverseDepthSigmaMeters =
        rcp(max(centerLinearDepthMeters * relativeDepthThreshold, minimumDepthThresholdMeters));

    float4 weightedSum = float4(0.0, 0.0, 0.0, 0.0);
    float totalWeight = 0.0;
    float bestSimilarity = -1.0;
    float4 bestFallback = float4(0.0, 0.0, 0.0, 1.0);

    const float4 samples[4] = {sampleCenter, sampleHorizontal, sampleVertical, sampleDiagonal};
    const float depths[4] = {depthCenter, depthHorizontal, depthVertical, depthDiagonal};
    static const float bilinearWeights[4] = {0.5625, 0.1875, 0.1875, 0.0625};

    [unroll]
    for (uint tapIndex = 0u; tapIndex < 4u; ++tapIndex) {
        const float neighborDepth = depths[tapIndex];
        if (neighborDepth <= 0.0) {
            continue;
        }
        const float normalizedDepthDifference = abs(neighborDepth - centerLinearDepthMeters) * inverseDepthSigmaMeters;
        const float depthWeight = rcp(1.0 + 2.5 * normalizedDepthDifference * normalizedDepthDifference);
        if (depthWeight > bestSimilarity) {
            bestSimilarity = depthWeight;
            bestFallback = samples[tapIndex];
        }
        const float combinedWeight = bilinearWeights[tapIndex] * depthWeight;
        weightedSum += samples[tapIndex] * combinedWeight;
        totalWeight += combinedWeight;
    }

    const float4 resolved = (totalWeight > 1.0e-4) ? (weightedSum / totalWeight) : bestFallback;
    const float3 sanitizedBounceRgb = float3(
        (isnan(resolved.x) || isinf(resolved.x)) ? 0.0 : max(resolved.x, 0.0),
        (isnan(resolved.y) || isinf(resolved.y)) ? 0.0 : max(resolved.y, 0.0),
        (isnan(resolved.z) || isinf(resolved.z)) ? 0.0 : max(resolved.z, 0.0));
    const float sanitizedOcclusion = (isnan(resolved.w) || isinf(resolved.w)) ? 1.0 : saturate(resolved.w);
    return float4(sanitizedBounceRgb, sanitizedOcclusion);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const uint viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    const uint viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    const uint viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const uint viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;

    const uint halfBackingWidthPixels = (targetWidthPixels + 1u) >> 1u;
    const uint halfBackingHeightPixels = (targetHeightPixels + 1u) >> 1u;
    const uint halfViewportWidthPixels = (viewportWidthPixels + 1u) >> 1u;
    const uint halfViewportHeightPixels = (viewportHeightPixels + 1u) >> 1u;
    const uint maximumViewportPixelX = min(viewportOriginX + viewportWidthPixels, targetWidthPixels) - 1u;
    const uint maximumViewportPixelY = min(viewportOriginY + viewportHeightPixels, targetHeightPixels) - 1u;

    const float2 inverseHalfBackingSize =
        float2(1.0 / float(max(halfBackingWidthPixels, 1u)), 1.0 / float(max(halfBackingHeightPixels, 1u)));
    const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
    const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;
    const int2 groupHalfOrigin = int2(int(groupIdentifier.x * 8u), int(groupIdentifier.y * 8u));

    const uint linearThreadIndex = groupThreadIdentifier.y * 8u + groupThreadIdentifier.x;
    populateHalfResolutionSharedSample(linearThreadIndex, groupHalfOrigin, halfViewportWidthPixels,
                                       halfViewportHeightPixels, viewportOriginX, viewportOriginY,
                                       maximumViewportPixelX, maximumViewportPixelY, targetWidthPixels,
                                       inverseHalfBackingSize, nearPlaneMeters, farPlaneMeters);
    const uint secondSharedIndex = linearThreadIndex + 64u;
    if (secondSharedIndex < filterSharedHalfTileSampleCount) {
        populateHalfResolutionSharedSample(secondSharedIndex, groupHalfOrigin, halfViewportWidthPixels,
                                           halfViewportHeightPixels, viewportOriginX, viewportOriginY,
                                           maximumViewportPixelX, maximumViewportPixelY, targetWidthPixels,
                                           inverseHalfBackingSize, nearPlaneMeters, farPlaneMeters);
    }
    GroupMemoryBarrierWithGroupSync();

    if (dispatchThreadIdentifier.x >= halfViewportWidthPixels || dispatchThreadIdentifier.y >= halfViewportHeightPixels) {
        return;
    }

    const uint tileX = groupThreadIdentifier.x + 1u;
    const uint tileY = groupThreadIdentifier.y + 1u;
    const uint rowUp = (tileY - 1u) * filterSharedHalfTileExtent;
    const uint rowCenter = tileY * filterSharedHalfTileExtent;
    const uint rowDown = (tileY + 1u) * filterSharedHalfTileExtent;

    const float4 sampleCenter = sharedHalfOcclusionAndBounce[rowCenter + tileX];
    const float depthCenter = sharedHalfLinearDepthMeters[rowCenter + tileX];
    const float4 sampleLeft = sharedHalfOcclusionAndBounce[rowCenter + tileX - 1u];
    const float depthLeft = sharedHalfLinearDepthMeters[rowCenter + tileX - 1u];
    const float4 sampleRight = sharedHalfOcclusionAndBounce[rowCenter + tileX + 1u];
    const float depthRight = sharedHalfLinearDepthMeters[rowCenter + tileX + 1u];
    const float4 sampleUp = sharedHalfOcclusionAndBounce[rowUp + tileX];
    const float depthUp = sharedHalfLinearDepthMeters[rowUp + tileX];
    const float4 sampleDown = sharedHalfOcclusionAndBounce[rowDown + tileX];
    const float depthDown = sharedHalfLinearDepthMeters[rowDown + tileX];
    const float4 sampleUpLeft = sharedHalfOcclusionAndBounce[rowUp + tileX - 1u];
    const float depthUpLeft = sharedHalfLinearDepthMeters[rowUp + tileX - 1u];
    const float4 sampleUpRight = sharedHalfOcclusionAndBounce[rowUp + tileX + 1u];
    const float depthUpRight = sharedHalfLinearDepthMeters[rowUp + tileX + 1u];
    const float4 sampleDownLeft = sharedHalfOcclusionAndBounce[rowDown + tileX - 1u];
    const float depthDownLeft = sharedHalfLinearDepthMeters[rowDown + tileX - 1u];
    const float4 sampleDownRight = sharedHalfOcclusionAndBounce[rowDown + tileX + 1u];
    const float depthDownRight = sharedHalfLinearDepthMeters[rowDown + tileX + 1u];

    const float relativeDepthThreshold = max(filterUniforms.bilateralParameters.x, 0.005);
    const float minimumDepthThresholdMeters = max(filterUniforms.bilateralParameters.y, 0.01);

    const uint baseFullX = viewportOriginX + dispatchThreadIdentifier.x * 2u;
    const uint baseFullY = viewportOriginY + dispatchThreadIdentifier.y * 2u;
    const uint viewportEndX = min(viewportOriginX + viewportWidthPixels, targetWidthPixels);
    const uint viewportEndY = min(viewportOriginY + viewportHeightPixels, targetHeightPixels);

    // Top-left full-res pixel (even X, even Y) reuses depthCenter already loaded in groupshared SRAM!
    if (baseFullX < viewportEndX && baseFullY < viewportEndY) {
        filteredOcclusionAndBounceTexture.Store(
            uint2(baseFullX, baseFullY),
            evaluateFourTapBilateralUpsample(depthCenter, relativeDepthThreshold, minimumDepthThresholdMeters,
                                             sampleCenter, depthCenter, sampleLeft, depthLeft, sampleUp, depthUp,
                                             sampleUpLeft, depthUpLeft));
    }
    // Top-right full-res pixel (odd X, even Y).
    if (baseFullX + 1u < viewportEndX && baseFullY < viewportEndY) {
        const uint depthBits = loadFilterVisibilityDepthBits(baseFullY * targetWidthPixels + (baseFullX + 1u));
        const float linearDepth =
            (depthBits == 0u) ? -1.0 : convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
        filteredOcclusionAndBounceTexture.Store(
            uint2(baseFullX + 1u, baseFullY),
            evaluateFourTapBilateralUpsample(linearDepth, relativeDepthThreshold, minimumDepthThresholdMeters,
                                             sampleCenter, depthCenter, sampleRight, depthRight, sampleUp, depthUp,
                                             sampleUpRight, depthUpRight));
    }
    // Bottom-left full-res pixel (even X, odd Y).
    if (baseFullX < viewportEndX && baseFullY + 1u < viewportEndY) {
        const uint depthBits = loadFilterVisibilityDepthBits((baseFullY + 1u) * targetWidthPixels + baseFullX);
        const float linearDepth =
            (depthBits == 0u) ? -1.0 : convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
        filteredOcclusionAndBounceTexture.Store(
            uint2(baseFullX, baseFullY + 1u),
            evaluateFourTapBilateralUpsample(linearDepth, relativeDepthThreshold, minimumDepthThresholdMeters,
                                             sampleCenter, depthCenter, sampleLeft, depthLeft, sampleDown, depthDown,
                                             sampleDownLeft, depthDownLeft));
    }
    // Bottom-right full-res pixel (odd X, odd Y).
    if (baseFullX + 1u < viewportEndX && baseFullY + 1u < viewportEndY) {
        const uint depthBits = loadFilterVisibilityDepthBits((baseFullY + 1u) * targetWidthPixels + (baseFullX + 1u));
        const float linearDepth =
            (depthBits == 0u) ? -1.0 : convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
        filteredOcclusionAndBounceTexture.Store(
            uint2(baseFullX + 1u, baseFullY + 1u),
            evaluateFourTapBilateralUpsample(linearDepth, relativeDepthThreshold, minimumDepthThresholdMeters,
                                             sampleCenter, depthCenter, sampleRight, depthRight, sampleDown, depthDown,
                                             sampleDownRight, depthDownRight));
    }
}
