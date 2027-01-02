// Shared constants, 16-byte std140 C++/Slang structs, zero-copy device field loaders, O(1) toroidal clipmap level
// selection, and border-padded atlas coordinates for Sparse Virtual Terrain Texturing (Barrett GDC 2008; Mittring
// SIGGRAPH 2008; van Waveren SIGGRAPH 2009 / id Tech 5 MegaTexture; Mayer 2010; see docs/credits.md). <= 250 lines.
#pragma once

static const uint virtualTerrainClipmapLevelCount = 12u;
static const uint virtualTerrainPagesPerClipmapSide = 16u;
static const uint virtualTerrainPagesPerClipmapLevel = 256u;
static const uint virtualTerrainTotalVirtualPageCount = 3072u;

static const uint virtualTerrainPageResolutionTexels = 128u;
static const uint virtualTerrainPageBorderTexels = 4u;
static const uint virtualTerrainPageInnerTexels = 120u;
static const uint virtualTerrainPageBlocksPerSide = 32u;
static const uint virtualTerrainPageBlockCount = 1024u;

static const uint virtualTerrainPhysicalAtlasColumns = 28u;
static const uint virtualTerrainPhysicalAtlasRows = 16u;
static const uint virtualTerrainPhysicalPoolPageCount = 448u;
static const uint virtualTerrainPhysicalAtlasWidthTexels = 3584u;
static const uint virtualTerrainPhysicalAtlasHeightTexels = 2048u;

static const uint virtualTerrainCompressedBatchPageCapacity = 8u;
static const uint virtualTerrainMaximumCompressedUploadCommits = 24u;
static const uint virtualTerrainScratchAtlasColumns = 4u;
static const uint virtualTerrainScratchAtlasRows = 2u;

static const uint virtualTerrainMaximumDirtyPagesPerFrame = 256u;
static const uint virtualTerrainMaximumInvalidationRegions = 8u;
static const uint virtualTerrainMarkPixelStride = 4u;

static const uint virtualTerrainPhysicalPageIndexMask = 0x3FFu;
static const uint virtualTerrainFlagAllocated = 1u << 10u;
static const uint virtualTerrainFlagDirty = 1u << 11u;
static const uint virtualTerrainFlagRequested = 1u << 12u;
static const uint virtualTerrainFlagResident = 1u << 13u;
static const uint virtualTerrainFlagPendingUpload = 1u << 14u;
static const uint virtualTerrainInvalidVirtualSlot = 0xFFFFFFFFu;
static const uint virtualTerrainOrphanPendingSlot = 0xFFFFFFFEu;
static const uint virtualTerrainJobFlagCompressedScratch = 1u << 16u;

static const uint virtualTerrainControlFlagFullReset = 1u << 0u;
static const uint virtualTerrainControlFlagCompressedAtlas = 1u << 1u;
static const uint virtualTerrainControlFlagCommitUploadsOnly = 1u << 2u;

// Telemetry and indirect compute dispatch buffer layout (16 uint32 words = 64 bytes):
// [0..6]  : requested, cachedHit, bakedDirty, allocatedPhysical, evictedPhysical, deferredBudget, frameIndex
// [8..10] : SDL_GPUIndirectDispatchCommand {bakeGroupsX, bakeGroupsY, bakeGroupsZ} (byte offset 32)
// [12..14]: SDL_GPUIndirectDispatchCommand {compressGroupsX, compressGroupsY, compressGroupsZ} (byte offset 48)
static const uint virtualTerrainCounterRequestedWord = 0u;
static const uint virtualTerrainCounterCachedHitWord = 1u;
static const uint virtualTerrainCounterBakedDirtyWord = 2u;
static const uint virtualTerrainCounterAllocatedPhysicalWord = 3u;
static const uint virtualTerrainCounterEvictedPhysicalWord = 4u;
static const uint virtualTerrainCounterDeferredBudgetWord = 5u;
static const uint virtualTerrainCounterFrameIndexWord = 6u;
static const uint virtualTerrainBakeIndirectDispatchWordOffset = 8u;
static const uint virtualTerrainCompressIndirectDispatchWordOffset = 12u;
static const uint virtualTerrainCompressedJobMetadataWordOffset = 16u;
static const uint virtualTerrainCounterWordCount = 24u;

static const float virtualTerrainMinimumUpwardCosine = 0.45;
static const float virtualTerrainFullBlendUpwardCosine = 0.55;
static const float virtualTerrainMinimumFootprintMeters = 0.006;
static const float virtualTerrainFullBlendFootprintMeters = 0.012;

// Matches C++ VirtualTerrainTexturingUniforms (560 bytes, 35 x 16B std140).
struct VirtualTerrainTexturingUniforms {
    // xy = observerChartEastSouthMeters, z = levelZeroTexelSizeMeters (0.02 m), w = farFadeEndMeters (38000 m).
    float4 observerChartAndRangeMeters;
    // x = inverseAtlasWidthTexels (1/3584), y = inverseAtlasHeightTexels (1/2048),
    // z = farFadeStartMeters (32000 m), w = activeFlag (> 0.5 active).
    float4 atlasMetricsAndActiveFlag;
    // Per clipmap level: xy = minimum global integer page coordinate (minimumPageX, minimumPageY),
    // zw = packed predictive streaming ellipsoid floats on levels 0..2 (0 on levels 3..11).
    int4 clipmapMinimumPageAndReserved[virtualTerrainClipmapLevelCount];
    // Per clipmap level: x = pageWorldSizeMeters, y = texelWorldSizeMeters,
    // z = inversePageWorldSizeMeters, w = levelUpperFootprintMeters.
    float4 clipmapLevelMetrics[virtualTerrainClipmapLevelCount];
    // x = frameIndex, y = maximumDirtyPagesThisFrame, z = fullInvalidateFlag, w = invalidationRegionCount.
    uint4 frameAndBudgetParameters;
    // Per spatial invalidation circle in chart XZ space: xy = centerChartEastSouthMeters, z = radiusMeters, w = 0.
    float4 invalidationChartCircles[virtualTerrainMaximumInvalidationRegions];
};

// Matches C++ VirtualTerrainDirtyPageJob (32 bytes, 2 x 16B std140).
struct VirtualTerrainDirtyPageJob {
    // xy = minimum chart (east, south) meters of usable inner 120x120 region, z = texelWorldSizeMeters, w = pageWorldSizeMeters.
    float4 pageChartOriginAndTexelMeters;
    // x = physicalTileColumn, y = physicalTileRow, z = virtualSlotIndex, w = clipmapLevel | jobFlags.
    uint4 physicalTileAndVirtualSlot;
};

// Matches C++ VirtualTerrainCompressedUploadCommits (384 bytes, 24 x 16B std140):
// x = virtualSlotIndex, y = physicalPageIndex, z = jobFrameIndex, w = reserved.
struct VirtualTerrainCompressedUploadCommits {
    uint4 committedPages[virtualTerrainMaximumCompressedUploadCommits];
};

#ifdef DERIVEAN_DXIL
typedef ByteAddressBuffer VirtualTerrainStateReadBuffer;
typedef ByteAddressBuffer VirtualTerrainPageTableReadBuffer;

float4 loadVirtualTerrainObserverChartAndRange(VirtualTerrainStateReadBuffer stateBuffer) {
    return asfloat(stateBuffer.Load4(0u));
}

float4 loadVirtualTerrainAtlasMetricsAndActiveFlag(VirtualTerrainStateReadBuffer stateBuffer) {
    return asfloat(stateBuffer.Load4(16u));
}

int2 loadVirtualTerrainClipmapMinimumPage(VirtualTerrainStateReadBuffer stateBuffer, int clipmapLevel) {
    return asint(stateBuffer.Load2(32u + uint(clipmapLevel) * 16u));
}

uint loadVirtualTerrainPageTableEntry(VirtualTerrainPageTableReadBuffer pageTableBuffer, uint virtualSlotIndex) {
    return pageTableBuffer.Load(virtualSlotIndex * 4u);
}
#else
typedef StructuredBuffer<VirtualTerrainTexturingUniforms> VirtualTerrainStateReadBuffer;
typedef StructuredBuffer<uint> VirtualTerrainPageTableReadBuffer;

float4 loadVirtualTerrainObserverChartAndRange(VirtualTerrainStateReadBuffer stateBuffer) {
    return stateBuffer[0u].observerChartAndRangeMeters;
}

float4 loadVirtualTerrainAtlasMetricsAndActiveFlag(VirtualTerrainStateReadBuffer stateBuffer) {
    return stateBuffer[0u].atlasMetricsAndActiveFlag;
}

int2 loadVirtualTerrainClipmapMinimumPage(VirtualTerrainStateReadBuffer stateBuffer, int clipmapLevel) {
    return stateBuffer[0u].clipmapMinimumPageAndReserved[clipmapLevel].xy;
}

uint loadVirtualTerrainPageTableEntry(VirtualTerrainPageTableReadBuffer pageTableBuffer, uint virtualSlotIndex) {
    return pageTableBuffer[virtualSlotIndex];
}
#endif

uint computeVirtualTerrainSlotIndex(uint clipmapLevel, int2 globalPageCoordinate) {
    const uint wrapMask = virtualTerrainPagesPerClipmapSide - 1u;
    const uint wrappedColumn = uint(globalPageCoordinate.x) & wrapMask;
    const uint wrappedRow = uint(globalPageCoordinate.y) & wrapMask;
    return clipmapLevel * virtualTerrainPagesPerClipmapLevel + wrappedRow * virtualTerrainPagesPerClipmapSide +
           wrappedColumn;
}

int2 computeExpectedVirtualTerrainGlobalPage(int2 minimumPageCoordinate, uint tableColumn, uint tableRow) {
    const uint wrapMask = virtualTerrainPagesPerClipmapSide - 1u;
    const uint offsetEast = (tableColumn - (uint(minimumPageCoordinate.x) & wrapMask)) & wrapMask;
    const uint offsetSouth = (tableRow - (uint(minimumPageCoordinate.y) & wrapMask)) & wrapMask;
    return minimumPageCoordinate + int2(int(offsetEast), int(offsetSouth));
}

bool isVirtualTerrainPageInsideWindow(int2 globalPageCoordinate, int2 minimumPageCoordinate, int marginPages) {
    const int2 localPage = globalPageCoordinate - minimumPageCoordinate;
    const int upperBoundExclusive = int(virtualTerrainPagesPerClipmapSide) - marginPages;
    return localPage.x >= marginPages && localPage.x < upperBoundExclusive && localPage.y >= marginPages &&
           localPage.y < upperBoundExclusive;
}

float computeVirtualTerrainLevelTexelMeters(float levelZeroTexelMeters, int clipmapLevel) {
    return levelZeroTexelMeters * exp2(float(clipmapLevel));
}

float computeVirtualTerrainLevelInversePageMeters(float levelZeroTexelMeters, int clipmapLevel) {
    return rcp(max(levelZeroTexelMeters * float(virtualTerrainPageInnerTexels) * exp2(float(clipmapLevel)), 1.0e-4));
}

// Closed-form O(1) lower bound on clipmap level from both screen footprint and observer distance (avoids scanning levels).
int computeVirtualTerrainStartClipmapLevel(float4 observerChartAndRange, float2 chartEastSouthMeters,
                                           float isotropicFootprintMeters) {
    const float levelZeroTexelMeters = max(observerChartAndRange.z, 1.0e-4);
    const float levelZeroPageMeters = levelZeroTexelMeters * float(virtualTerrainPageInnerTexels);
    const float desiredTexelMeters = max(isotropicFootprintMeters, levelZeroTexelMeters);
    const int densityLevel =
        clamp(int(floor(log2(max(desiredTexelMeters / levelZeroTexelMeters, 1.0)))), 0,
              int(virtualTerrainClipmapLevelCount) - 1);
    const float2 observerDelta = abs(chartEastSouthMeters - observerChartAndRange.xy);
    const float maximumAxisDeltaMeters = max(observerDelta.x, observerDelta.y);
    const int windowLowerBoundLevel =
        clamp(int(floor(log2(max(maximumAxisDeltaMeters / (8.0 * levelZeroPageMeters), 1.0)))), 0,
              int(virtualTerrainClipmapLevelCount) - 1);
    return max(densityLevel, windowLowerBoundLevel);
}

float computeVirtualTerrainCoarseCrossFadeWeight(float2 scaledChart, int2 minimumPage, int clipmapLevel, int marginPages,
                                                 float desiredTexelMeters, float levelTexelMeters) {
    if (clipmapLevel + 1 >= int(virtualTerrainClipmapLevelCount)) {
        return 0.0;
    }
    const float2 relativePages = scaledChart - float2(minimumPage);
    const float innerLow = float(marginPages);
    const float innerHigh = float(virtualTerrainPagesPerClipmapSide) - float(marginPages);
    const float edgeDistancePages =
        min(min(relativePages.x - innerLow, innerHigh - relativePages.x),
            min(relativePages.y - innerLow, innerHigh - relativePages.y));
    const float windowEdgeFade = 1.0 - smoothstep(0.0, 0.5, edgeDistancePages);
    const float densityFade = smoothstep(1.80, 2.0, desiredTexelMeters / max(levelTexelMeters, 1.0e-4));
    return saturate(max(windowEdgeFade, densityFade));
}

// Zero-copy level resolver reading ONLY 8 bytes per checked level (typically 1 iteration!) directly from stateBuffer.
int resolveVirtualTerrainClipmapLevelFromBuffer(VirtualTerrainStateReadBuffer stateBuffer, float4 observerChartAndRange,
                                                float2 chartEastSouthMeters, float isotropicFootprintMeters,
                                                out int2 globalPageCoordinateOut, out float coarseCrossFadeWeightOut) {
    const float levelZeroTexelMeters = max(observerChartAndRange.z, 1.0e-4);
    const float desiredTexelMeters = max(isotropicFootprintMeters, levelZeroTexelMeters);
    const int startLevel =
        computeVirtualTerrainStartClipmapLevel(observerChartAndRange, chartEastSouthMeters, isotropicFootprintMeters);

    for (int level = startLevel; level < int(virtualTerrainClipmapLevelCount); ++level) {
        const float inversePageMeters = computeVirtualTerrainLevelInversePageMeters(levelZeroTexelMeters, level);
        const float2 scaledChart = chartEastSouthMeters * inversePageMeters;
        const int2 candidatePage = int2(floor(scaledChart));
        const int2 minimumPage = loadVirtualTerrainClipmapMinimumPage(stateBuffer, level);
        const int marginPages = (level + 1 == int(virtualTerrainClipmapLevelCount)) ? 0 : 1;
        if (isVirtualTerrainPageInsideWindow(candidatePage, minimumPage, marginPages)) {
            globalPageCoordinateOut = candidatePage;
            coarseCrossFadeWeightOut = computeVirtualTerrainCoarseCrossFadeWeight(
                scaledChart, minimumPage, level, marginPages, desiredTexelMeters,
                computeVirtualTerrainLevelTexelMeters(levelZeroTexelMeters, level));
            return level;
        }
    }

    globalPageCoordinateOut = int2(0, 0);
    coarseCrossFadeWeightOut = 0.0;
    return -1;
}

// Maps page-local normalized coordinates [0..1] into border-padded physical atlas UVs so bilinear taps along every
// 128x128 tile boundary sample identical baked neighbor texels inside the 4-texel border with zero cross-tile bleed.
float2 computeVirtualTerrainPhysicalAtlasCoordinate(uint physicalPageIndex, float2 localNormalizedPageCoordinate,
                                                    float2 inverseAtlasExtentTexels) {
    const uint physicalColumn = physicalPageIndex % virtualTerrainPhysicalAtlasColumns;
    const uint physicalRow = physicalPageIndex / virtualTerrainPhysicalAtlasColumns;
    const float2 clampedLocal = saturate(localNormalizedPageCoordinate);
    const float2 tileOriginTexels = float2(
        float(physicalColumn * virtualTerrainPageResolutionTexels),
        float(physicalRow * virtualTerrainPageResolutionTexels));
    const float2 paddedTexelCoordinate =
        tileOriginTexels + float2(float(virtualTerrainPageBorderTexels), float(virtualTerrainPageBorderTexels)) +
        clampedLocal * float(virtualTerrainPageInnerTexels);
    return paddedTexelCoordinate * inverseAtlasExtentTexels;
}
