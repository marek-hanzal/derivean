// Pass 3 of Sparse Virtual Terrain Texturing: deterministic single-workgroup persistent LRU page allocator & evictor.
// Refreshes cache-hit MRU timestamps, allocates free or oldest-LRU physical pages coarse-to-fine within the per-frame
// bake budget, emits dirty page bake jobs, and populates indirect bake dispatch args (0 workgroups when warm!).
#include "virtual-terrain-texturing/VirtualTerrainTexturingShared.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<uint> virtualPageTable : register(u0, space1);
RWStructuredBuffer<int2> virtualPageGlobalCoordinates : register(u1, space1);
RWStructuredBuffer<uint4> physicalPageMetadata : register(u2, space1);
RWStructuredBuffer<VirtualTerrainDirtyPageJob> dirtyPageWorkList : register(u3, space1);
RWStructuredBuffer<uint> indirectDispatchAndCounters : register(u4, space1);
ConstantBuffer<VirtualTerrainTexturingUniforms> virtualTerrainUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VirtualTerrainTexturingUniforms> virtualTerrainUniforms;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> virtualPageTable;
[[vk::binding(1, 1)]] RWStructuredBuffer<int2> virtualPageGlobalCoordinates;
[[vk::binding(2, 1)]] RWStructuredBuffer<uint4> physicalPageMetadata;
[[vk::binding(3, 1)]] RWStructuredBuffer<VirtualTerrainDirtyPageJob> dirtyPageWorkList;
[[vk::binding(4, 1)]] RWStructuredBuffer<uint> indirectDispatchAndCounters;
#endif

static const uint virtualBitmaskWords = virtualTerrainTotalVirtualPageCount / 32u;
static const uint physicalBitmaskWords = virtualTerrainPhysicalPoolPageCount / 32u;
static const uint wordsPerClipmapLevel = virtualTerrainPagesPerClipmapLevel / 32u;

groupshared uint sharedPendingRebakeMask[virtualBitmaskWords];
groupshared uint sharedPendingAllocationMask[virtualBitmaskWords];
groupshared uint sharedUnusedPhysicalMask[physicalBitmaskWords];
groupshared uint sharedTelemetryCounters[3];

bool acquireFreeOrLeastRecentlyUsedPhysicalPage(uint currentFrameIndex, inout uint allocatedPhysicalCountInOut,
                                                inout uint evictedPhysicalCountInOut, out uint physicalPageIndexOut) {
    [loop]
    for (uint wordIndex = 0u; wordIndex < physicalBitmaskWords; ++wordIndex) {
        const uint mask = sharedUnusedPhysicalMask[wordIndex];
        if (mask != 0u) {
            const uint bitOffset = firstbitlow(mask);
            sharedUnusedPhysicalMask[wordIndex] = mask & ~(1u << bitOffset);
            physicalPageIndexOut = wordIndex * 32u + bitOffset;
            ++allocatedPhysicalCountInOut;
            return true;
        }
    }

    uint oldestTimestamp = currentFrameIndex;
    uint victimPageIndex = virtualTerrainInvalidVirtualSlot;
    [loop]
    for (uint candidateIndex = 0u; candidateIndex < virtualTerrainPhysicalPoolPageCount; ++candidateIndex) {
        const uint4 metadata = physicalPageMetadata[candidateIndex];
        if (metadata.x == virtualTerrainInvalidVirtualSlot) {
            continue;
        }
        if (metadata.y < currentFrameIndex &&
            (victimPageIndex == virtualTerrainInvalidVirtualSlot || metadata.y < oldestTimestamp)) {
            oldestTimestamp = metadata.y;
            victimPageIndex = candidateIndex;
        }
    }
    if (victimPageIndex == virtualTerrainInvalidVirtualSlot) {
        physicalPageIndexOut = 0u;
        return false;
    }

    const uint evictedOwnerSlot = physicalPageMetadata[victimPageIndex].x;
    if (evictedOwnerSlot < virtualTerrainTotalVirtualPageCount) {
        virtualPageTable[evictedOwnerSlot] &=
            ~(virtualTerrainFlagAllocated | virtualTerrainFlagDirty | virtualTerrainFlagResident);
    }
    physicalPageMetadata[victimPageIndex] = uint4(virtualTerrainInvalidVirtualSlot, 0u, 0u, 0u);
    ++evictedPhysicalCountInOut;
    physicalPageIndexOut = victimPageIndex;
    return true;
}

void enqueueVirtualTerrainBakeJob(uint jobSlot, uint virtualSlotIndex, uint physicalPageIndex, int2 globalPage,
                                  uint clipmapLevel) {
    const float4 levelMetrics = virtualTerrainUniforms.clipmapLevelMetrics[clipmapLevel];
    const uint physicalColumn = physicalPageIndex % virtualTerrainPhysicalAtlasColumns;
    const uint physicalRow = physicalPageIndex / virtualTerrainPhysicalAtlasColumns;
    VirtualTerrainDirtyPageJob job;
    job.pageChartOriginAndTexelMeters = float4(
        float(globalPage.x) * levelMetrics.x,
        float(globalPage.y) * levelMetrics.x,
        levelMetrics.y,
        levelMetrics.x);
    job.physicalTileAndVirtualSlot = uint4(physicalColumn, physicalRow, virtualSlotIndex, clipmapLevel);
    dirtyPageWorkList[jobSlot] = job;
}

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 localThread : SV_GroupThreadID) {
    const uint lane = localThread.x;
    const uint frameIndex = virtualTerrainUniforms.frameAndBudgetParameters.x;
    const uint bakeBudget =
        min(virtualTerrainUniforms.frameAndBudgetParameters.y, virtualTerrainMaximumDirtyPagesPerFrame);

    if (lane < virtualBitmaskWords) {
        sharedPendingRebakeMask[lane] = 0u;
        sharedPendingAllocationMask[lane] = 0u;
    }
    if (lane < physicalBitmaskWords) {
        sharedUnusedPhysicalMask[lane] = 0u;
    }
    if (lane < 3u) {
        sharedTelemetryCounters[lane] = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    // Parallel classification of all 3,072 virtual clipmap slots across 256 threads.
    [unroll]
    for (uint level = 0u; level < virtualTerrainClipmapLevelCount; ++level) {
        const uint slotIndex = level * virtualTerrainPagesPerClipmapLevel + lane;
        const uint pageWord = virtualPageTable[slotIndex];
        if ((pageWord & virtualTerrainFlagRequested) == 0u) {
            continue;
        }
        InterlockedAdd(sharedTelemetryCounters[0], 1u);
        const uint bitWordIndex = slotIndex >> 5u;
        const uint bitMask = 1u << (slotIndex & 31u);
        if ((pageWord & virtualTerrainFlagAllocated) != 0u) {
            const uint physicalIndex = pageWord & virtualTerrainPhysicalPageIndexMask;
            physicalPageMetadata[physicalIndex].y = frameIndex;
            const bool needsRebake =
                (pageWord & virtualTerrainFlagDirty) != 0u || (pageWord & virtualTerrainFlagResident) == 0u;
            if (needsRebake) {
                InterlockedOr(sharedPendingRebakeMask[bitWordIndex], bitMask);
            } else {
                InterlockedAdd(sharedTelemetryCounters[1], 1u);
            }
        } else {
            InterlockedOr(sharedPendingAllocationMask[bitWordIndex], bitMask);
        }
    }

    // Parallel census of all 448 physical pool slots.
    [unroll]
    for (uint pass = 0u; pass < 2u; ++pass) {
        const uint physicalIndex = pass * 256u + lane;
        if (physicalIndex < virtualTerrainPhysicalPoolPageCount) {
            if (physicalPageMetadata[physicalIndex].x == virtualTerrainInvalidVirtualSlot) {
                InterlockedOr(sharedUnusedPhysicalMask[physicalIndex >> 5u], 1u << (physicalIndex & 31u));
            } else {
                InterlockedAdd(sharedTelemetryCounters[2], 1u);
            }
        }
    }
    GroupMemoryBarrierWithGroupSync();

    if (lane != 0u) {
        return;
    }

    uint bakedDirtyCount = 0u;
    uint allocatedPhysicalCount = sharedTelemetryCounters[2];
    uint evictedPhysicalCount = 0u;
    uint deferredBudgetCount = 0u;

    // Prioritize dirty already-allocated pages coarse-to-fine, then allocate newly requested pages coarse-to-fine.
    for (uint phase = 0u; phase < 2u; ++phase) {
        for (int level = int(virtualTerrainClipmapLevelCount) - 1; level >= 0; --level) {
            const uint firstWord = uint(level) * wordsPerClipmapLevel;
            const int2 minimumWindowPage = virtualTerrainUniforms.clipmapMinimumPageAndReserved[level].xy;
            for (uint offsetWord = 0u; offsetWord < wordsPerClipmapLevel; ++offsetWord) {
                uint pendingBits = (phase == 0u) ? sharedPendingRebakeMask[firstWord + offsetWord]
                                                 : sharedPendingAllocationMask[firstWord + offsetWord];
                while (pendingBits != 0u) {
                    const uint bitIndex = firstbitlow(pendingBits);
                    pendingBits &= (pendingBits - 1u);
                    const uint slotIndex = (firstWord + offsetWord) * 32u + bitIndex;
                    if (bakedDirtyCount >= bakeBudget) {
                        ++deferredBudgetCount;
                        continue;
                    }
                    if (phase == 0u) {
                        const uint existingWord = virtualPageTable[slotIndex];
                        const uint physicalIndex = existingWord & virtualTerrainPhysicalPageIndexMask;
                        const int2 globalPage = virtualPageGlobalCoordinates[slotIndex];
                        enqueueVirtualTerrainBakeJob(bakedDirtyCount++, slotIndex, physicalIndex, globalPage,
                                                     uint(level));
                        virtualPageTable[slotIndex] =
                            (existingWord & ~virtualTerrainFlagDirty) | virtualTerrainFlagResident;
                        physicalPageMetadata[physicalIndex] =
                            uint4(slotIndex, frameIndex, virtualTerrainFlagAllocated | virtualTerrainFlagResident, 0u);
                    } else {
                        uint physicalIndex = 0u;
                        if (!acquireFreeOrLeastRecentlyUsedPhysicalPage(frameIndex, allocatedPhysicalCount,
                                                                        evictedPhysicalCount, physicalIndex)) {
                            ++deferredBudgetCount;
                            continue;
                        }
                        const uint localIndex = slotIndex - uint(level) * virtualTerrainPagesPerClipmapLevel;
                        const uint tableColumn = localIndex & (virtualTerrainPagesPerClipmapSide - 1u);
                        const uint tableRow = localIndex / virtualTerrainPagesPerClipmapSide;
                        const int2 globalPage =
                            computeExpectedVirtualTerrainGlobalPage(minimumWindowPage, tableColumn, tableRow);
                        virtualPageGlobalCoordinates[slotIndex] = globalPage;
                        virtualPageTable[slotIndex] =
                            (physicalIndex & virtualTerrainPhysicalPageIndexMask) | virtualTerrainFlagAllocated |
                            virtualTerrainFlagRequested | virtualTerrainFlagResident;
                        physicalPageMetadata[physicalIndex] =
                            uint4(slotIndex, frameIndex, virtualTerrainFlagAllocated | virtualTerrainFlagResident, 0u);
                        enqueueVirtualTerrainBakeJob(bakedDirtyCount++, slotIndex, physicalIndex, globalPage,
                                                     uint(level));
                    }
                }
            }
        }
    }

    indirectDispatchAndCounters[virtualTerrainCounterRequestedWord] = sharedTelemetryCounters[0];
    indirectDispatchAndCounters[virtualTerrainCounterCachedHitWord] = sharedTelemetryCounters[1];
    indirectDispatchAndCounters[virtualTerrainCounterBakedDirtyWord] = bakedDirtyCount;
    indirectDispatchAndCounters[virtualTerrainCounterAllocatedPhysicalWord] = allocatedPhysicalCount;
    indirectDispatchAndCounters[virtualTerrainCounterEvictedPhysicalWord] = evictedPhysicalCount;
    indirectDispatchAndCounters[virtualTerrainCounterDeferredBudgetWord] = deferredBudgetCount;
    indirectDispatchAndCounters[virtualTerrainCounterFrameIndexWord] = frameIndex;

    // Emit indirect compute dispatch arguments for BakeVirtualTerrainPages: (16, 16, bakedDirtyCount) when dirty,
    // strictly (0, 1, 1) when warm -> 0.00 ms GPU baking cost on steady frames!
    indirectDispatchAndCounters[virtualTerrainBakeIndirectDispatchWordOffset + 0u] =
        (bakedDirtyCount > 0u) ? (virtualTerrainPageResolutionTexels / 8u) : 0u;
    indirectDispatchAndCounters[virtualTerrainBakeIndirectDispatchWordOffset + 1u] =
        (bakedDirtyCount > 0u) ? (virtualTerrainPageResolutionTexels / 8u) : 1u;
    indirectDispatchAndCounters[virtualTerrainBakeIndirectDispatchWordOffset + 2u] =
        (bakedDirtyCount > 0u) ? bakedDirtyCount : 1u;
}
