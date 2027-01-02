// Pass 1 of Yusov (SIGGRAPH 2013) Epipolar Sampling God Rays: samples Reverse-Z visibilityDepthBuffer along 512
// epipolar slices x 256 samples inside the active DRS viewport, detects mountain/ridge depth discontinuities,
// performs O(log N) groupshared left/right interpolation-source scans, and compacts raymarch worklist items for 100%
// SIMD-coherent sparse volumetric raymarching in Pass 2.
// Reference: Yusov, E. (2013), SIGGRAPH 2013 / Intel Corporation (docs/credits.md).
#include "epipolar-god-rays/EpipolarGodRaysShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t0, space0);
WTexture2D<float> epipolarDepthTexture : register(u0, space1);
WTexture2D<uint> epipolarInterpolationSourceTexture : register(u1, space1);
RWStructuredBuffer<float4> epipolarSliceEndpointsBuffer : register(u2, space1);
RWStructuredBuffer<uint> epipolarRaymarchWorkListBuffer : register(u3, space1);
RWStructuredBuffer<uint> epipolarIndirectDispatchAndCountersBuffer : register(u4, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<EpipolarGodRaysUniforms> epipolarUniforms : register(b1, space2);
#else
// SDL Metal compute ABI: uniforms -> readonly storage buffers -> readwrite storage buffers; rw textures in texture space.
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<EpipolarGodRaysUniforms> epipolarUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(2, 1)]] RWStructuredBuffer<float4> epipolarSliceEndpointsBuffer;
[[vk::binding(3, 1)]] RWStructuredBuffer<uint> epipolarRaymarchWorkListBuffer;
[[vk::binding(4, 1)]] RWStructuredBuffer<uint> epipolarIndirectDispatchAndCountersBuffer;
[[vk::binding(0, 1)]] WTexture2D<float> epipolarDepthTexture;
[[vk::binding(1, 1)]] WTexture2D<uint> epipolarInterpolationSourceTexture;
#endif

groupshared float4 sharedSliceEndpoints;
groupshared float sharedLinearDepthMeters[epipolarSampleCount];
groupshared uint sharedLeftSourceIndex[epipolarSampleCount];
groupshared uint sharedRightSourceIndex[epipolarSampleCount];
groupshared uint sharedGroupSourceCount;
groupshared uint sharedGroupDiscontinuityCount;
groupshared uint sharedGlobalSourceOffset;

uint loadEpipolarVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

bool hasEpipolarDepthDiscontinuity(float depthMetersA, float depthMetersB) {
    const bool skyA = depthMetersA >= epipolarSkyDepthThresholdMeters;
    const bool skyB = depthMetersB >= epipolarSkyDepthThresholdMeters;
    if (skyA != skyB) {
        return true;
    }
    if (skyA) {
        return false;
    }
    const float absoluteDifferenceMeters = abs(depthMetersA - depthMetersB);
    const float maximumDepthMeters = max(max(depthMetersA, depthMetersB), 1.0);
    return absoluteDifferenceMeters > epipolarDiscontinuityAbsoluteMeters &&
           (absoluteDifferenceMeters / maximumDepthMeters) > epipolarDiscontinuityRelativeThreshold;
}

[numthreads(epipolarBuildThreadGroupSize, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupIdentifier : SV_GroupID, uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint sliceIndex = groupIdentifier.y;
    const uint sampleIndex = groupThreadIdentifier.x;
    if (sliceIndex >= epipolarSliceCount || sampleIndex >= epipolarSampleCount) {
        return;
    }

    if (sampleIndex == 0u) {
        float2 entryNormalizedDevice = float2(0.0, 0.0);
        float2 exitNormalizedDevice = float2(0.0, 1.0);
        resolveEpipolarSliceEndpoints(sliceIndex, epipolarUniforms, entryNormalizedDevice, exitNormalizedDevice);
        sharedSliceEndpoints = float4(entryNormalizedDevice, exitNormalizedDevice);
        epipolarSliceEndpointsBuffer[sliceIndex] = sharedSliceEndpoints;
        sharedGroupSourceCount = 0u;
        sharedGroupDiscontinuityCount = 0u;
        sharedGlobalSourceOffset = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    const float sampleFraction = float(sampleIndex) * (1.0 / float(epipolarMaximumSampleIndex));
    const float2 sampleNormalizedDevice = lerp(sharedSliceEndpoints.xy, sharedSliceEndpoints.zw, sampleFraction);
    const float2 viewportCoordinate =
        float2(sampleNormalizedDevice.x * 0.5 + 0.5, 0.5 - sampleNormalizedDevice.y * 0.5);

    const uint targetWidthPixels = max(cameraFrame.targetAndViewportDimensions.x, 1u);
    const uint targetHeightPixels = max(cameraFrame.targetAndViewportDimensions.y, 1u);
    const uint viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    const uint viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    const uint viewportWidthPixels = max(cameraFrame.viewportExtentAndReserved.x, 1u);
    const uint viewportHeightPixels = max(cameraFrame.viewportExtentAndReserved.y, 1u);

    const uint2 localPixelCoordinate = uint2(clamp(
        floor(viewportCoordinate * float2(float(viewportWidthPixels), float(viewportHeightPixels))),
        float2(0.0, 0.0), float2(float(viewportWidthPixels - 1u), float(viewportHeightPixels - 1u))));
    const uint pixelX = min(viewportOriginX + localPixelCoordinate.x, targetWidthPixels - 1u);
    const uint pixelY = min(viewportOriginY + localPixelCoordinate.y, targetHeightPixels - 1u);

    const uint depthBits = loadEpipolarVisibilityDepthBits(pixelY * targetWidthPixels + pixelX);
    float linearViewDepthMeters = epipolarSkyLinearDepthMeters;
    if (depthBits != 0u) {
        linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
            asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w,
            cameraFrame.viewRightScaledAndFarPlaneMeters.w);
        if (!isfinite(linearViewDepthMeters) || linearViewDepthMeters <= 0.0) {
            linearViewDepthMeters = epipolarSkyLinearDepthMeters;
        }
    }

    sharedLinearDepthMeters[sampleIndex] = linearViewDepthMeters;
    epipolarDepthTexture.Store(uint2(sampleIndex, sliceIndex), linearViewDepthMeters);
    GroupMemoryBarrierWithGroupSync();

    const float centerDepthMeters = sharedLinearDepthMeters[sampleIndex];
    const bool leftDiscontinuity =
        (sampleIndex > 0u) && hasEpipolarDepthDiscontinuity(sharedLinearDepthMeters[sampleIndex - 1u], centerDepthMeters);
    const bool rightDiscontinuity =
        (sampleIndex < epipolarMaximumSampleIndex) &&
        hasEpipolarDepthDiscontinuity(centerDepthMeters, sharedLinearDepthMeters[sampleIndex + 1u]);
    const bool hasDepthDiscontinuity = leftDiscontinuity || rightDiscontinuity;
    const bool isCoarseAnchorSample =
        (sampleIndex == 0u) || (sampleIndex == epipolarMaximumSampleIndex) ||
        ((sampleIndex & (epipolarCoarseSampleStride - 1u)) == 0u);
    const bool isRaymarchSourceSample = isCoarseAnchorSample || hasDepthDiscontinuity;

    sharedLeftSourceIndex[sampleIndex] = isRaymarchSourceSample ? sampleIndex : 0u;
    sharedRightSourceIndex[sampleIndex] = isRaymarchSourceSample ? sampleIndex : epipolarMaximumSampleIndex;
    GroupMemoryBarrierWithGroupSync();

    // 8-pass inclusive Hillis-Steele max-prefix (left source) and min-suffix (right source) scan across all 256 samples.
    [unroll]
    for (uint stepOffset = 1u; stepOffset < epipolarSampleCount; stepOffset <<= 1u) {
        const uint candidateLeft =
            (sampleIndex >= stepOffset)
                ? max(sharedLeftSourceIndex[sampleIndex], sharedLeftSourceIndex[sampleIndex - stepOffset])
                : sharedLeftSourceIndex[sampleIndex];
        const uint candidateRight =
            (sampleIndex + stepOffset < epipolarSampleCount)
                ? min(sharedRightSourceIndex[sampleIndex], sharedRightSourceIndex[sampleIndex + stepOffset])
                : sharedRightSourceIndex[sampleIndex];
        GroupMemoryBarrierWithGroupSync();
        sharedLeftSourceIndex[sampleIndex] = candidateLeft;
        sharedRightSourceIndex[sampleIndex] = candidateRight;
        GroupMemoryBarrierWithGroupSync();
    }

    const uint packedSources =
        packEpipolarInterpolationSources(sharedLeftSourceIndex[sampleIndex], sharedRightSourceIndex[sampleIndex]);
    epipolarInterpolationSourceTexture.Store(uint2(sampleIndex, sliceIndex), packedSources);

    uint localWorkOffset = 0u;
    if (isRaymarchSourceSample) {
        InterlockedAdd(sharedGroupSourceCount, 1u, localWorkOffset);
        if (hasDepthDiscontinuity) {
            InterlockedAdd(sharedGroupDiscontinuityCount, 1u);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    if (sampleIndex == 0u && sharedGroupSourceCount > 0u) {
        InterlockedAdd(epipolarIndirectDispatchAndCountersBuffer[epipolarCounterRaymarchedWord],
                       sharedGroupSourceCount, sharedGlobalSourceOffset);
        const uint updatedTotalSources = sharedGlobalSourceOffset + sharedGroupSourceCount;
        const uint requiredGroupCount =
            (updatedTotalSources + epipolarRaymarchThreadGroupSize - 1u) / epipolarRaymarchThreadGroupSize;
        InterlockedMax(epipolarIndirectDispatchAndCountersBuffer[epipolarIndirectDispatchGroupXWord],
                       requiredGroupCount);
        if (sharedGroupDiscontinuityCount > 0u) {
            InterlockedAdd(epipolarIndirectDispatchAndCountersBuffer[epipolarCounterDiscontinuityWord],
                           sharedGroupDiscontinuityCount);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    if (isRaymarchSourceSample) {
        const uint workListIndex = sharedGlobalSourceOffset + localWorkOffset;
        epipolarRaymarchWorkListBuffer[workListIndex] = (sliceIndex << 16u) | sampleIndex;
    }
}
