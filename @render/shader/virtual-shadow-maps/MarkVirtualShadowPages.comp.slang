// Pass 2 of Virtual Shadow Maps: reads the Reverse-Z visibility depth buffer, projects each visible surface pixel
// into clipmap light space, and L1-guarded atomically marks required virtual shadow pages (including border-adjacent
// PCF neighbors and clipmap transition levels).
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "virtual-shadow-maps/VirtualShadowMapShared.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t0, space0);
RWStructuredBuffer<uint> virtualPageTable : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms : register(b2, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> virtualPageTable;
#endif

uint loadMarkVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

void markVirtualPageIfValid(int clipmapLevel, int2 globalPageCoordinate) {
    if (clipmapLevel < 0 || clipmapLevel >= int(virtualShadowClipmapLevelCount)) {
        return;
    }
    const int2 minimumPageCoordinate = virtualShadowUniforms.clipmapMinimumPageAndReserved[clipmapLevel].xy;
    if (!isGlobalPageInsideClipmapWindow(globalPageCoordinate, minimumPageCoordinate, 0)) {
        return;
    }
    const uint virtualSlotIndex = computeVirtualShadowPageSlotIndex(uint(clipmapLevel), globalPageCoordinate);
    // L1-cached read check avoids 99%+ of redundant atomic writes across coherent 8x8 screen tiles.
    if ((virtualPageTable[virtualSlotIndex] & virtualShadowFlagRequested) == 0u) {
        InterlockedOr(virtualPageTable[virtualSlotIndex], virtualShadowFlagRequested);
    }
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const uint viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;
    if (threadIdentifier.x >= viewportWidthPixels || threadIdentifier.y >= viewportHeightPixels) {
        return;
    }

    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const uint pixelX = cameraFrame.targetAndViewportDimensions.z + threadIdentifier.x;
    const uint pixelY = cameraFrame.targetAndViewportDimensions.w + threadIdentifier.y;
    if (pixelX >= targetWidthPixels || pixelY >= targetHeightPixels) {
        return;
    }

    const uint depthBits = loadMarkVisibilityDepthBits(pixelY * targetWidthPixels + pixelX);
    if (depthBits == 0u) {
        return;
    }

    const float2 normalizedScreenCoordinate =
        (float2(float(threadIdentifier.x) + 0.5, float(threadIdentifier.y) + 0.5)) *
        cameraFrame.viewportOriginAndInverseSize.zw;
    const float normalizedDeviceX = normalizedScreenCoordinate.x * 2.0 - 1.0;
    const float normalizedDeviceY = 1.0 - normalizedScreenCoordinate.y * 2.0;
    const float3 eyeRelativeRay = cameraFrame.viewLookAndNearPlaneMeters.xyz +
                                  cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDeviceX +
                                  cameraFrame.viewUpScaledAndReserved.xyz * normalizedDeviceY;
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        asfloat(depthBits), cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);
    const float3 surfaceOffsetFromEyeMeters = eyeRelativeRay * linearViewDepthMeters;
    const float eyeDistanceMeters = length(surfaceOffsetFromEyeMeters);
    if (eyeDistanceMeters > virtualShadowUniforms.sunElevationFadeAndFadeEndMeters.w) {
        return;
    }

    const float3 anchorPointMeters = surfaceOffsetFromEyeMeters + surfaceUniforms.eyeMetersAndRadius.xyz;
    const float3 lightSpacePointMeters =
        projectAnchorPointToVirtualShadowLightSpace(virtualShadowUniforms, anchorPointMeters);

    int2 primaryGlobalPage = int2(0, 0);
    const int primaryLevel = resolveVirtualShadowClipmapLevel(
        virtualShadowUniforms, lightSpacePointMeters.xy, eyeDistanceMeters, 1, primaryGlobalPage);
    if (primaryLevel < 0) {
        return;
    }

    markVirtualPageIfValid(primaryLevel, primaryGlobalPage);

    // Mark adjacent neighbor page when pixel lies within 5 texels of a page boundary so rotated PCF never hits gaps.
    const float pageWorldSizeMeters = virtualShadowUniforms.clipmapLevelMetrics[primaryLevel].x;
    const float2 localPageFraction =
        (lightSpacePointMeters.xy - float2(primaryGlobalPage) * pageWorldSizeMeters) / pageWorldSizeMeters;
    const float borderGuardFraction = 5.0 / float(virtualShadowPageResolutionTexels);
    const int neighborOffsetX =
        localPageFraction.x < borderGuardFraction ? -1 : (localPageFraction.x > (1.0 - borderGuardFraction) ? 1 : 0);
    const int neighborOffsetY =
        localPageFraction.y < borderGuardFraction ? -1 : (localPageFraction.y > (1.0 - borderGuardFraction) ? 1 : 0);
    if (neighborOffsetX != 0) {
        markVirtualPageIfValid(primaryLevel, primaryGlobalPage + int2(neighborOffsetX, 0));
    }
    if (neighborOffsetY != 0) {
        markVirtualPageIfValid(primaryLevel, primaryGlobalPage + int2(0, neighborOffsetY));
    }
    if (neighborOffsetX != 0 && neighborOffsetY != 0) {
        markVirtualPageIfValid(primaryLevel, primaryGlobalPage + int2(neighborOffsetX, neighborOffsetY));
    }

    // Mark coarser level page in the outer 15% clipmap transition band for seamless inter-level cross-fading.
    if (primaryLevel + 1 < int(virtualShadowClipmapLevelCount)) {
        const float levelZeroTexelMeters = max(virtualShadowUniforms.lightRightAndLevelZeroTexelMeters.w, 1.0e-3);
        const float levelUpperDistanceMeters = 512.0 * levelZeroTexelMeters * exp2(float(primaryLevel + 1));
        if (eyeDistanceMeters >= levelUpperDistanceMeters * 0.85) {
            const float coarsePageWorldSizeMeters = virtualShadowUniforms.clipmapLevelMetrics[primaryLevel + 1].x;
            const int2 coarseGlobalPage = int2(floor(lightSpacePointMeters.xy / coarsePageWorldSizeMeters));
            markVirtualPageIfValid(primaryLevel + 1, coarseGlobalPage);
        }
    }
}
