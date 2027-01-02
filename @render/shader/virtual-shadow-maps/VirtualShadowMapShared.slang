// Shared constants, 16-byte std140 C++/Slang structs, toroidal clipmap addressing, and light-space projection helpers
// for Clipmap Virtual Shadow Maps with Persistent Page Cache (Epic Games / Wright, Karis & Wihlidal 2021-2022;
// see docs/credits.md). Strictly <= 250 lines.
#pragma once

static const uint virtualShadowClipmapLevelCount = 10u;
static const uint virtualShadowPagesPerClipmapSide = 16u;
static const uint virtualShadowPagesPerClipmapLevel = 256u;
static const uint virtualShadowTotalVirtualPageCount = 2560u;
static const uint virtualShadowPageResolutionTexels = 128u;
static const uint virtualShadowPhysicalAtlasSidePages = 32u;
static const uint virtualShadowPhysicalPoolPageCount = 1024u;
static const uint virtualShadowPhysicalAtlasResolutionTexels = 4096u;
static const uint virtualShadowMaximumDirtyPagesPerFrame = 256u;
static const uint virtualShadowMaximumPatchPageDrawPairs = 65536u;
static const uint virtualShadowMaximumInvalidationRegions = 8u;

static const uint virtualShadowPhysicalPageIndexMask = 0x3FFu;
static const uint virtualShadowFlagAllocated = 1u << 10u;
static const uint virtualShadowFlagDirty = 1u << 11u;
static const uint virtualShadowFlagRequested = 1u << 12u;
static const uint virtualShadowFlagValidDepth = 1u << 13u;
static const uint virtualShadowInvalidVirtualSlot = 0xFFFFFFFFu;

// Counter and indirect command layout in indirectDrawAndCounters (24 uints = 96 bytes, 16-byte aligned sections):
// [0..5]   : Telemetry (requested, cachedHit, renderedDirty, allocatedPhysical, evictedPhysical, deferredBudget)
// [8..11]  : SDL_GPUIndirectDrawCommand {6, renderedDirtyPageCount, 0, 0} (byte offset 32)
// [12..14] : SDL_GPUIndirectDispatchCommand {renderedDirtyPageCount, 1, 1} (byte offset 48)
// [16..20] : SDL_GPUIndexedIndirectDrawCommand {576, pairCount, 0, 0, 0} (byte offset 64)
static const uint virtualShadowCounterRequestedWord = 0u;
static const uint virtualShadowCounterCachedHitWord = 1u;
static const uint virtualShadowCounterRenderedDirtyWord = 2u;
static const uint virtualShadowCounterAllocatedPhysicalWord = 3u;
static const uint virtualShadowCounterEvictedPhysicalWord = 4u;
static const uint virtualShadowCounterDeferredBudgetWord = 5u;
static const uint virtualShadowCounterFrameIndexWord = 6u;
static const uint virtualShadowClearIndirectDrawWordOffset = 8u;
static const uint virtualShadowCullIndirectDispatchWordOffset = 12u;
static const uint virtualShadowTerrainIndirectDrawWordOffset = 16u;

// Matches C++ VirtualShadowMapUniforms (544 bytes, 34 x 16B std140).
struct VirtualShadowMapUniforms {
    // xyz = cached light direction unit vector (toward light), w = activeLightSelector (0=none, 1=sun, 2=moon).
    float4 lightDirectionAndActiveSelector;
    // xyz = orthonormal light-right unit vector, w = levelZeroTexelSizeMeters (0.125 m).
    float4 lightRightAndLevelZeroTexelMeters;
    // xyz = orthonormal light-up unit vector, w = cacheEpochOriginLightDepthMeters.
    float4 lightUpAndEpochOriginLightDepth;
    // xyz = observerAnchorMeters, w = farHorizonFadeStartMeters (48000 m).
    float4 observerAnchorAndFadeStartMeters;
    // x = sunElevationFade [0..1], y = inversePhysicalAtlasResolution (1/4096),
    // z = levelZeroPageSizeMeters (16 m), w = farHorizonFadeEndMeters (60000 m).
    float4 sunElevationFadeAndFadeEndMeters;
    // Per clipmap level: xy = minimum global integer page coordinate (minPageX, minPageY), zw = reserved.
    int4 clipmapMinimumPageAndReserved[virtualShadowClipmapLevelCount];
    // Per clipmap level: x = pageWorldSizeMeters, y = texelWorldSizeMeters,
    // z = minimumLightDepthMeters, w = inverseDepthSpanMeters.
    float4 clipmapLevelMetrics[virtualShadowClipmapLevelCount];
    // x = frameIndex, y = maxDirtyPagesThisFrame, z = fullInvalidateFlag, w = invalidationRegionCount.
    uint4 frameAndBudgetParameters;
    // Per spatial invalidation sphere: x = centerLightEastMeters, y = centerLightNorthMeters, z = radiusMeters, w = 0.
    float4 invalidationLightSpheres[virtualShadowMaximumInvalidationRegions];
};

// Matches C++ VirtualShadowDirtyPageJob (48 bytes, 3 x 16B std140).
struct VirtualShadowDirtyPageJob {
    // x = minimumLightEastMeters, y = minimumLightNorthMeters, z = pageWorldSizeMeters, w = inversePageWorldSizeMeters.
    float4 pageLightOriginAndSizeMeters;
    // x = minimumLightDepthMeters, y = inverseDepthSpanMeters, z = tileOriginPixelX, w = tileOriginPixelY.
    float4 depthRangeAndTilePixelOrigin;
    // x = physicalTileColumn, y = physicalTileRow, z = virtualSlotIndex, w = clipmapLevel.
    uint4 physicalTileAndVirtualSlot;
};

// Matches C++ VirtualShadowPatchPageDrawPair (8 bytes).
struct VirtualShadowPatchPageDrawPair {
    uint leafPatchIndex;
    uint dirtyPageJobIndex;
};

#ifdef DERIVEAN_DXIL
typedef ByteAddressBuffer VirtualShadowPageTableReadBuffer;
uint loadVirtualShadowPageTableEntry(VirtualShadowPageTableReadBuffer pageTableBuffer, uint virtualSlotIndex) {
    return pageTableBuffer.Load(virtualSlotIndex * 4u);
}
#else
typedef StructuredBuffer<uint> VirtualShadowPageTableReadBuffer;
uint loadVirtualShadowPageTableEntry(VirtualShadowPageTableReadBuffer pageTableBuffer, uint virtualSlotIndex) {
    return pageTableBuffer[virtualSlotIndex];
}
#endif

// Projects an anchor-relative 3D point (meters) into cache-epoch-locked light space:
// x = lightEastMeters, y = lightNorthMeters, z = lightDepthMeters (increases away from the light).
float3 projectAnchorPointToVirtualShadowLightSpace(VirtualShadowMapUniforms virtualShadowUniforms,
                                                   float3 anchorPointMeters) {
    return float3(
        dot(anchorPointMeters, virtualShadowUniforms.lightRightAndLevelZeroTexelMeters.xyz),
        dot(anchorPointMeters, virtualShadowUniforms.lightUpAndEpochOriginLightDepth.xyz),
        dot(anchorPointMeters, -virtualShadowUniforms.lightDirectionAndActiveSelector.xyz));
}

uint computeVirtualShadowPageSlotIndex(uint clipmapLevel, int2 globalPageCoordinate) {
    const uint tableColumn = uint(globalPageCoordinate.x) & (virtualShadowPagesPerClipmapSide - 1u);
    const uint tableRow = uint(globalPageCoordinate.y) & (virtualShadowPagesPerClipmapSide - 1u);
    return clipmapLevel * virtualShadowPagesPerClipmapLevel + tableRow * virtualShadowPagesPerClipmapSide + tableColumn;
}

int2 resolveExpectedGlobalPageCoordinate(int2 minimumPageCoordinate, uint tableColumn, uint tableRow) {
    const uint wrapMask = virtualShadowPagesPerClipmapSide - 1u;
    const uint offsetColumn = (tableColumn - (uint(minimumPageCoordinate.x) & wrapMask)) & wrapMask;
    const uint offsetRow = (tableRow - (uint(minimumPageCoordinate.y) & wrapMask)) & wrapMask;
    return minimumPageCoordinate + int2(int(offsetColumn), int(offsetRow));
}

bool isGlobalPageInsideClipmapWindow(int2 globalPageCoordinate, int2 minimumPageCoordinate, int borderMarginPages) {
    const int2 relativePage = globalPageCoordinate - minimumPageCoordinate;
    const int upperBoundExclusive = int(virtualShadowPagesPerClipmapSide) - borderMarginPages;
    return relativePage.x >= borderMarginPages && relativePage.x < upperBoundExclusive &&
           relativePage.y >= borderMarginPages && relativePage.y < upperBoundExclusive;
}

// Selects the finest clipmap level matching screen-space footprint density while keeping the receiver inside
// the clipmap window (with border margin so rotated PCF taps remain inside the 16x16 toroidal grid).
int resolveVirtualShadowClipmapLevel(VirtualShadowMapUniforms virtualShadowUniforms, float2 lightPlanePositionMeters,
                                     float eyeDistanceMeters, int borderMarginPages,
                                     out int2 globalPageCoordinateOut) {
    const float levelZeroTexelMeters = max(virtualShadowUniforms.lightRightAndLevelZeroTexelMeters.w, 1.0e-3);
    const float desiredTexelMeters = max(eyeDistanceMeters * (1.0 / 512.0), levelZeroTexelMeters);
    const int minimumDensityLevel =
        clamp(int(floor(log2(max(desiredTexelMeters / levelZeroTexelMeters, 1.0)))), 0,
              int(virtualShadowClipmapLevelCount) - 1);

    [unroll]
    for (int level = 0; level < int(virtualShadowClipmapLevelCount); ++level) {
        if (level < minimumDensityLevel) {
            continue;
        }
        const float pageWorldSizeMeters = virtualShadowUniforms.clipmapLevelMetrics[level].x;
        const int2 candidatePage = int2(floor(lightPlanePositionMeters / pageWorldSizeMeters));
        const int effectiveMargin = (level + 1 == int(virtualShadowClipmapLevelCount)) ? 0 : borderMarginPages;
        if (isGlobalPageInsideClipmapWindow(candidatePage,
                                            virtualShadowUniforms.clipmapMinimumPageAndReserved[level].xy,
                                            effectiveMargin)) {
            globalPageCoordinateOut = candidatePage;
            return level;
        }
    }
    globalPageCoordinateOut = int2(0, 0);
    return -1;
}
