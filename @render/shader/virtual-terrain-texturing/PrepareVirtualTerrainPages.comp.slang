// Pass 1 of Sparse Virtual Terrain Texturing: resets per-frame request flags, frees physical pages scrolled outside
// toroidal chart clipmap windows, and processes full-cache resets or bounded chart-space regional invalidations.
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<uint> virtualPageTable : register(u0, space1);
RWStructuredBuffer<int2> virtualPageGlobalCoordinates : register(u1, space1);
RWStructuredBuffer<uint4> physicalPageMetadata : register(u2, space1);
RWStructuredBuffer<uint> indirectDispatchAndCounters : register(u3, space1);
ConstantBuffer<VirtualTerrainTexturingUniforms> virtualTerrainUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VirtualTerrainTexturingUniforms> virtualTerrainUniforms;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> virtualPageTable;
[[vk::binding(1, 1)]] RWStructuredBuffer<int2> virtualPageGlobalCoordinates;
[[vk::binding(2, 1)]] RWStructuredBuffer<uint4> physicalPageMetadata;
[[vk::binding(3, 1)]] RWStructuredBuffer<uint> indirectDispatchAndCounters;
#endif

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID) {
    const uint slotIndex = dispatchThreadIdentifier.x;
    if (slotIndex >= virtualTerrainTotalVirtualPageCount) {
        return;
    }

    if (slotIndex == 0u) {
        [unroll]
        for (uint counterWord = 0u; counterWord < 16u; ++counterWord) {
            indirectDispatchAndCounters[counterWord] = 0u;
        }
    }

    const bool fullResetRequested = virtualTerrainUniforms.frameAndBudgetParameters.z != 0u;
    if (fullResetRequested) {
        virtualPageTable[slotIndex] = 0u;
        virtualPageGlobalCoordinates[slotIndex] = int2(0, 0);
        if (slotIndex < virtualTerrainPhysicalPoolPageCount) {
            physicalPageMetadata[slotIndex] = uint4(virtualTerrainInvalidVirtualSlot, 0u, 0u, 0u);
        }
        return;
    }

    uint entry = virtualPageTable[slotIndex] & ~virtualTerrainFlagRequested;
    if ((entry & virtualTerrainFlagAllocated) == 0u) {
        virtualPageTable[slotIndex] = 0u;
        return;
    }

    const uint level = slotIndex / virtualTerrainPagesPerClipmapLevel;
    const uint levelOffset = slotIndex - level * virtualTerrainPagesPerClipmapLevel;
    const uint column = levelOffset & (virtualTerrainPagesPerClipmapSide - 1u);
    const uint row = levelOffset / virtualTerrainPagesPerClipmapSide;
    const int2 minimumWindowPage = virtualTerrainUniforms.clipmapMinimumPageAndReserved[level].xy;
    const int2 expectedGlobalPage = computeExpectedVirtualTerrainGlobalPage(minimumWindowPage, column, row);
    const int2 cachedGlobalPage = virtualPageGlobalCoordinates[slotIndex];

    if (cachedGlobalPage.x != expectedGlobalPage.x || cachedGlobalPage.y != expectedGlobalPage.y) {
        const uint evictedPhysicalIndex = entry & virtualTerrainPhysicalPageIndexMask;
        physicalPageMetadata[evictedPhysicalIndex] = uint4(virtualTerrainInvalidVirtualSlot, 0u, 0u, 0u);
        virtualPageGlobalCoordinates[slotIndex] = expectedGlobalPage;
        virtualPageTable[slotIndex] = 0u;
        return;
    }

    const uint regionCount =
        min(virtualTerrainUniforms.frameAndBudgetParameters.w, virtualTerrainMaximumInvalidationRegions);
    if (regionCount > 0u) {
        const float pageSpanMeters = virtualTerrainUniforms.clipmapLevelMetrics[level].x;
        const float borderMarginMeters =
            virtualTerrainUniforms.clipmapLevelMetrics[level].y * float(virtualTerrainPageBorderTexels);
        const float2 boundsMinimum =
            float2(expectedGlobalPage) * pageSpanMeters - float2(borderMarginMeters, borderMarginMeters);
        const float2 boundsMaximum =
            float2(expectedGlobalPage + int2(1, 1)) * pageSpanMeters + float2(borderMarginMeters, borderMarginMeters);
        [loop]
        for (uint regionIndex = 0u; regionIndex < regionCount; ++regionIndex) {
            const float4 circle = virtualTerrainUniforms.invalidationChartCircles[regionIndex];
            const float2 nearest = clamp(circle.xy, boundsMinimum, boundsMaximum);
            const float2 offset = circle.xy - nearest;
            const float radius = max(circle.z, 0.0);
            if (dot(offset, offset) <= radius * radius) {
                entry |= virtualTerrainFlagDirty;
                break;
            }
        }
    }

    virtualPageTable[slotIndex] = entry;
}
