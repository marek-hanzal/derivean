// Pass 1 of Virtual Shadow Maps: clears per-frame request bits, frees physical pages scrolled outside toroidal
// clipmap windows, processes full-cache resets (sun angular shift / horizon crossing / frame switch) and spatial
// world-region dirty invalidations without stalling the GPU.
#include "virtual-shadow-maps/VirtualShadowMapShared.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<uint> virtualPageTable : register(u0, space1);
RWStructuredBuffer<int2> virtualPageGlobalCoordinates : register(u1, space1);
RWStructuredBuffer<uint4> physicalPageMetadata : register(u2, space1);
RWStructuredBuffer<uint> indirectDrawAndCounters : register(u3, space1);
ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> virtualPageTable;
[[vk::binding(1, 1)]] RWStructuredBuffer<int2> virtualPageGlobalCoordinates;
[[vk::binding(2, 1)]] RWStructuredBuffer<uint4> physicalPageMetadata;
[[vk::binding(3, 1)]] RWStructuredBuffer<uint> indirectDrawAndCounters;
#endif

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint virtualSlotIndex = threadIdentifier.x;
    if (virtualSlotIndex >= virtualShadowTotalVirtualPageCount) {
        return;
    }

    if (virtualSlotIndex == 0u) {
        [unroll]
        for (uint wordIndex = 0u; wordIndex < 24u; ++wordIndex) {
            indirectDrawAndCounters[wordIndex] = 0u;
        }
    }

    const bool fullInvalidate = virtualShadowUniforms.frameAndBudgetParameters.z != 0u;
    if (fullInvalidate) {
        virtualPageTable[virtualSlotIndex] = 0u;
        virtualPageGlobalCoordinates[virtualSlotIndex] = int2(0, 0);
        if (virtualSlotIndex < virtualShadowPhysicalPoolPageCount) {
            physicalPageMetadata[virtualSlotIndex] = uint4(virtualShadowInvalidVirtualSlot, 0u, 0u, 0u);
        }
        return;
    }

    uint pageEntry = virtualPageTable[virtualSlotIndex];
    // Clear previous frame's request bit so Pass 2 marks strictly visible pages for this frame.
    pageEntry &= ~virtualShadowFlagRequested;

    if ((pageEntry & virtualShadowFlagAllocated) == 0u) {
        virtualPageTable[virtualSlotIndex] = 0u;
        return;
    }

    const uint clipmapLevel = virtualSlotIndex / virtualShadowPagesPerClipmapLevel;
    const uint localSlotIndex = virtualSlotIndex - clipmapLevel * virtualShadowPagesPerClipmapLevel;
    const uint tableColumn = localSlotIndex % virtualShadowPagesPerClipmapSide;
    const uint tableRow = localSlotIndex / virtualShadowPagesPerClipmapSide;
    const int2 minimumPageCoordinate = virtualShadowUniforms.clipmapMinimumPageAndReserved[clipmapLevel].xy;
    const int2 expectedGlobalPageCoordinate =
        resolveExpectedGlobalPageCoordinate(minimumPageCoordinate, tableColumn, tableRow);
    const int2 storedGlobalPageCoordinate = virtualPageGlobalCoordinates[virtualSlotIndex];

    // If toroidal wrapping moved this slot to a brand-new global page coordinate, release the evicted physical page.
    if (storedGlobalPageCoordinate.x != expectedGlobalPageCoordinate.x ||
        storedGlobalPageCoordinate.y != expectedGlobalPageCoordinate.y) {
        const uint physicalPageIndex = pageEntry & virtualShadowPhysicalPageIndexMask;
        physicalPageMetadata[physicalPageIndex] = uint4(virtualShadowInvalidVirtualSlot, 0u, 0u, 0u);
        virtualPageTable[virtualSlotIndex] = 0u;
        virtualPageGlobalCoordinates[virtualSlotIndex] = expectedGlobalPageCoordinate;
        return;
    }

    // Check bounded spatial world-region invalidations (terrain edits, bolide impacts, Meso tile evolution).
    const uint invalidationRegionCount =
        min(virtualShadowUniforms.frameAndBudgetParameters.w, virtualShadowMaximumInvalidationRegions);
    if (invalidationRegionCount > 0u) {
        const float pageWorldSizeMeters = virtualShadowUniforms.clipmapLevelMetrics[clipmapLevel].x;
        const float2 pageMinimumLightPlane = float2(expectedGlobalPageCoordinate) * pageWorldSizeMeters;
        const float2 pageMaximumLightPlane = pageMinimumLightPlane + float2(pageWorldSizeMeters, pageWorldSizeMeters);
        [loop]
        for (uint regionIndex = 0u; regionIndex < invalidationRegionCount; ++regionIndex) {
            const float4 regionSphere = virtualShadowUniforms.invalidationLightSpheres[regionIndex];
            const float2 closestPoint = clamp(regionSphere.xy, pageMinimumLightPlane, pageMaximumLightPlane);
            const float2 deltaMeters = regionSphere.xy - closestPoint;
            const float radiusMeters = max(regionSphere.z, 0.0);
            if (dot(deltaMeters, deltaMeters) <= radiusMeters * radiusMeters) {
                pageEntry |= virtualShadowFlagDirty;
                break;
            }
        }
    }

    virtualPageTable[virtualSlotIndex] = pageEntry;
}
