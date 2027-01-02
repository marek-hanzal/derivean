// Pass 2 of Sparse Virtual Terrain Texturing: reads Reverse-Z visibility depth and resolved surface samples at
// deterministic 4x4 sub-sampled cadence, selects matching clipmap level + outer crossfade level, and L1-guarded
// atomically marks required virtual terrain pages (skipping sky, non-terrain channels, and sheer cliff walls).
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t0, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t1, space0);
RWStructuredBuffer<uint> virtualPageTable : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<VirtualTerrainTexturingUniforms> virtualTerrainUniforms : register(b2, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<VirtualTerrainTexturingUniforms> virtualTerrainUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(1, 0)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> virtualPageTable;
#endif

uint loadMarkTerrainDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

ResolvedSurfaceSample loadMarkTerrainSurfaceSample(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load<ResolvedSurfaceSample>(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex];
#endif
}

uint requestVirtualTerrainPageAndReadEntry(int clipmapLevel, int2 globalPageCoordinate) {
    if (clipmapLevel < 0 || clipmapLevel >= int(virtualTerrainClipmapLevelCount)) {
        return 0u;
    }
    const int2 minimumWindowPage = virtualTerrainUniforms.clipmapMinimumPageAndReserved[clipmapLevel].xy;
    if (!isVirtualTerrainPageInsideWindow(globalPageCoordinate, minimumWindowPage, 0)) {
        return 0u;
    }
    const uint slotIndex = computeVirtualTerrainSlotIndex(uint(clipmapLevel), globalPageCoordinate);
    const uint currentEntry = virtualPageTable[slotIndex];
    if ((currentEntry & virtualTerrainFlagRequested) == 0u) {
        InterlockedOr(virtualPageTable[slotIndex], virtualTerrainFlagRequested);
    }
    return currentEntry;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const uint viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;
    const uint localPixelX = dispatchThreadIdentifier.x * virtualTerrainMarkPixelStride;
    const uint localPixelY = dispatchThreadIdentifier.y * virtualTerrainMarkPixelStride;
    if (localPixelX >= viewportWidthPixels || localPixelY >= viewportHeightPixels) {
        return;
    }

    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const uint pixelX = cameraFrame.targetAndViewportDimensions.z + localPixelX;
    const uint pixelY = cameraFrame.targetAndViewportDimensions.w + localPixelY;
    if (pixelX >= targetWidthPixels || pixelY >= targetHeightPixels) {
        return;
    }

    const uint pixelLinearIndex = pixelY * targetWidthPixels + pixelX;
    const uint depthBits = loadMarkTerrainDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        return;
    }
    const ResolvedSurfaceSample sample = loadMarkTerrainSurfaceSample(pixelLinearIndex);
    if (unpackResolvedSampleChannelIdentifier(sample.word0.w) != visibilityChannelGpuTerrainMeshlet) {
        return;
    }

    const float2 normalizedScreen =
        float2(float(localPixelX) + 0.5, float(localPixelY) + 0.5) * cameraFrame.viewportOriginAndInverseSize.zw;
    const float3 eyeRelativeRay =
        cameraFrame.viewLookAndNearPlaneMeters.xyz +
        cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * (normalizedScreen.x * 2.0 - 1.0) +
        cameraFrame.viewUpScaledAndReserved.xyz * (1.0 - normalizedScreen.y * 2.0);
    const float linearDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);
    const float3 surfaceOffsetMeters = eyeRelativeRay * linearDepthMeters;
    const float eyeDistanceMeters = length(surfaceOffsetMeters);
    if (eyeDistanceMeters >= virtualTerrainUniforms.observerChartAndRangeMeters.w) {
        return;
    }

    const float3 surfacePointMeters = surfaceOffsetMeters + surfaceUniforms.localObserverAndSolarRadiusRadians.xyz;
    const float3 radialUpUnit = surfacePointMeters / max(length(surfacePointMeters), 1.0);
    const float3 surfaceNormalUnit = unpackOctahedralUnitNormalSnorm16(sample.word0.x);
    const float upwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    if (upwardCosine < 0.40) {
        return;
    }

    const float2 horizontalAndVerticalFootprint = unpackHalf2Words(sample.word1.x);
    const float normalUpAbs = max(abs(upwardCosine), 0.18);
    const float normalHorizontalAbs = max(sqrt(max(1.0 - normalUpAbs * normalUpAbs, 0.0)), 0.18);
    const float isotropicFootprintMeters = clamp(
        horizontalAndVerticalFootprint.x < 63.5
            ? (horizontalAndVerticalFootprint.x * normalUpAbs)
            : (horizontalAndVerticalFootprint.y * normalHorizontalAbs),
        1.0e-3, 64.0);
    if (isotropicFootprintMeters < virtualTerrainMinimumFootprintMeters) {
        return;
    }

    const float3 materialCoordinatesMeters =
        reconstructChartCoordinatesFromEyeRelative(surfaceOffsetMeters, surfaceUniforms.eyeMetersAndRadius);
    const float4 observerChartAndRange = virtualTerrainUniforms.observerChartAndRangeMeters;
    const float levelZeroTexelMeters = max(observerChartAndRange.z, 1.0e-4);
    const float desiredTexelMeters = max(isotropicFootprintMeters, levelZeroTexelMeters);
    const int startLevel = computeVirtualTerrainStartClipmapLevel(
        observerChartAndRange, materialCoordinatesMeters.xz, isotropicFootprintMeters);

    int primaryLevel = -1;
    int2 primaryGlobalPage = int2(0, 0);
    float coarseCrossFadeWeight = 0.0;
    for (int level = startLevel; level < int(virtualTerrainClipmapLevelCount); ++level) {
        const float inversePageMeters = computeVirtualTerrainLevelInversePageMeters(levelZeroTexelMeters, level);
        const float2 scaledChart = materialCoordinatesMeters.xz * inversePageMeters;
        const int2 candidatePage = int2(floor(scaledChart));
        const int2 minimumPage = virtualTerrainUniforms.clipmapMinimumPageAndReserved[level].xy;
        const int marginPages = (level + 1 == int(virtualTerrainClipmapLevelCount)) ? 0 : 1;
        if (isVirtualTerrainPageInsideWindow(candidatePage, minimumPage, marginPages)) {
            primaryLevel = level;
            primaryGlobalPage = candidatePage;
            coarseCrossFadeWeight = computeVirtualTerrainCoarseCrossFadeWeight(
                scaledChart, minimumPage, level, marginPages, desiredTexelMeters,
                computeVirtualTerrainLevelTexelMeters(levelZeroTexelMeters, level));
            break;
        }
    }
    if (primaryLevel < 0) {
        return;
    }

    const uint primaryEntry = requestVirtualTerrainPageAndReadEntry(primaryLevel, primaryGlobalPage);
    const bool needCoarseFallbackWarmup =
        (primaryEntry & (virtualTerrainFlagAllocated | virtualTerrainFlagResident)) !=
        (virtualTerrainFlagAllocated | virtualTerrainFlagResident);
    if ((coarseCrossFadeWeight > 0.01 || needCoarseFallbackWarmup) &&
        primaryLevel + 1 < int(virtualTerrainClipmapLevelCount)) {
        const float inverseCoarsePageSize = virtualTerrainUniforms.clipmapLevelMetrics[primaryLevel + 1].z;
        const int2 coarseGlobalPage = int2(floor(materialCoordinatesMeters.xz * inverseCoarsePageSize));
        requestVirtualTerrainPageAndReadEntry(primaryLevel + 1, coarseGlobalPage);
    }
}
