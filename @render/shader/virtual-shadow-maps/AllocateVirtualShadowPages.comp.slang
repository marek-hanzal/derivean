// Cohesive single-workgroup compute kernel (269 lines): Pass 3 deterministic persistent LRU page allocator & eviction
// manager; refreshes cache-hit MRU timestamps, allocates free/LRU physical pages coarse-to-fine within per-frame dirty
// budget, emits dirty page jobs, and writes exact indirect draw/dispatch commands (0 instances on warm steady frames).
#include "virtual-shadow-maps/VirtualShadowMapShared.slang"

#ifdef DERIVEAN_DXIL
RWStructuredBuffer<uint> virtualPageTable : register(u0, space1);
RWStructuredBuffer<int2> virtualPageGlobalCoordinates : register(u1, space1);
RWStructuredBuffer<uint4> physicalPageMetadata : register(u2, space1);
RWStructuredBuffer<VirtualShadowDirtyPageJob> dirtyPageWorkList : register(u3, space1);
RWStructuredBuffer<uint> indirectDrawAndCounters : register(u4, space1);
ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VirtualShadowMapUniforms> virtualShadowUniforms;
[[vk::binding(0, 1)]] RWStructuredBuffer<uint> virtualPageTable;
[[vk::binding(1, 1)]] RWStructuredBuffer<int2> virtualPageGlobalCoordinates;
[[vk::binding(2, 1)]] RWStructuredBuffer<uint4> physicalPageMetadata;
[[vk::binding(3, 1)]] RWStructuredBuffer<VirtualShadowDirtyPageJob> dirtyPageWorkList;
[[vk::binding(4, 1)]] RWStructuredBuffer<uint> indirectDrawAndCounters;
#endif

static const uint virtualPageBitmaskWordCount = virtualShadowTotalVirtualPageCount / 32u;
static const uint physicalPageBitmaskWordCount = virtualShadowPhysicalPoolPageCount / 32u;

groupshared uint sharedNeedDirtyExistingBitmask[virtualPageBitmaskWordCount];
groupshared uint sharedNeedAllocateBitmask[virtualPageBitmaskWordCount];
groupshared uint sharedFreePhysicalBitmask[physicalPageBitmaskWordCount];
groupshared uint sharedRequestedPageCount;
groupshared uint sharedCachedHitPageCount;
groupshared uint sharedInitialAllocatedPhysicalCount;

bool popLowestFreePhysicalPage(out uint physicalPageIndexOut) {
    [loop]
    for (uint wordIndex = 0u; wordIndex < physicalPageBitmaskWordCount; ++wordIndex) {
        const uint wordMask = sharedFreePhysicalBitmask[wordIndex];
        if (wordMask != 0u) {
            const uint bitIndex = firstbitlow(wordMask);
            sharedFreePhysicalBitmask[wordIndex] = wordMask & ~(1u << bitIndex);
            physicalPageIndexOut = wordIndex * 32u + bitIndex;
            return true;
        }
    }
    physicalPageIndexOut = 0u;
    return false;
}

bool evictOldestLeastRecentlyUsedPhysicalPage(uint currentFrameIndex, out uint physicalPageIndexOut) {
    bool foundCandidate = false;
    uint oldestFrameIndex = currentFrameIndex;
    uint chosenPhysicalPageIndex = 0u;
    [loop]
    for (uint pageIndex = 0u; pageIndex < virtualShadowPhysicalPoolPageCount; ++pageIndex) {
        const uint4 metadata = physicalPageMetadata[pageIndex];
        if (metadata.x == virtualShadowInvalidVirtualSlot) {
            continue;
        }
        // Never evict a page actively requested during the current frame.
        if (metadata.y < currentFrameIndex && (!foundCandidate || metadata.y < oldestFrameIndex)) {
            foundCandidate = true;
            oldestFrameIndex = metadata.y;
            chosenPhysicalPageIndex = pageIndex;
        }
    }
    if (!foundCandidate) {
        physicalPageIndexOut = 0u;
        return false;
    }
    const uint previousOwnerVirtualSlot = physicalPageMetadata[chosenPhysicalPageIndex].x;
    if (previousOwnerVirtualSlot < virtualShadowTotalVirtualPageCount) {
        virtualPageTable[previousOwnerVirtualSlot] &=
            ~(virtualShadowFlagAllocated | virtualShadowFlagDirty | virtualShadowFlagValidDepth);
    }
    physicalPageMetadata[chosenPhysicalPageIndex] = uint4(virtualShadowInvalidVirtualSlot, 0u, 0u, 0u);
    physicalPageIndexOut = chosenPhysicalPageIndex;
    return true;
}

VirtualShadowDirtyPageJob buildDirtyPageJob(uint virtualSlotIndex, uint physicalPageIndex,
                                            int2 globalPageCoordinate, uint clipmapLevel) {
    const float4 levelMetrics = virtualShadowUniforms.clipmapLevelMetrics[clipmapLevel];
    const float pageWorldSizeMeters = levelMetrics.x;
    const uint physicalTileColumn = physicalPageIndex % virtualShadowPhysicalAtlasSidePages;
    const uint physicalTileRow = physicalPageIndex / virtualShadowPhysicalAtlasSidePages;

    VirtualShadowDirtyPageJob job;
    job.pageLightOriginAndSizeMeters = float4(
        float(globalPageCoordinate.x) * pageWorldSizeMeters,
        float(globalPageCoordinate.y) * pageWorldSizeMeters,
        pageWorldSizeMeters,
        1.0 / max(pageWorldSizeMeters, 1.0e-4));
    job.depthRangeAndTilePixelOrigin = float4(
        levelMetrics.z,
        levelMetrics.w,
        float(physicalTileColumn * virtualShadowPageResolutionTexels),
        float(physicalTileRow * virtualShadowPageResolutionTexels));
    job.physicalTileAndVirtualSlot = uint4(physicalTileColumn, physicalTileRow, virtualSlotIndex, clipmapLevel);
    return job;
}

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint laneIndex = groupThreadIdentifier.x;
    const uint currentFrameIndex = virtualShadowUniforms.frameAndBudgetParameters.x;
    const uint maximumDirtyPagesThisFrame =
        min(virtualShadowUniforms.frameAndBudgetParameters.y, virtualShadowMaximumDirtyPagesPerFrame);

    if (laneIndex < virtualPageBitmaskWordCount) {
        sharedNeedDirtyExistingBitmask[laneIndex] = 0u;
        sharedNeedAllocateBitmask[laneIndex] = 0u;
    }
    if (laneIndex < physicalPageBitmaskWordCount) {
        sharedFreePhysicalBitmask[laneIndex] = 0u;
    }
    if (laneIndex == 0u) {
        sharedRequestedPageCount = 0u;
        sharedCachedHitPageCount = 0u;
        sharedInitialAllocatedPhysicalCount = 0u;
    }
    GroupMemoryBarrierWithGroupSync();

    // Step 1: Parallel scan of all 2,560 virtual page table slots (10 levels x 256 threads).
    [unroll]
    for (uint clipmapLevel = 0u; clipmapLevel < virtualShadowClipmapLevelCount; ++clipmapLevel) {
        const uint virtualSlotIndex = clipmapLevel * virtualShadowPagesPerClipmapLevel + laneIndex;
        const uint entry = virtualPageTable[virtualSlotIndex];
        if ((entry & virtualShadowFlagRequested) == 0u) {
            continue;
        }
        InterlockedAdd(sharedRequestedPageCount, 1u);
        const uint wordIndex = virtualSlotIndex >> 5u;
        const uint bitMask = 1u << (virtualSlotIndex & 31u);
        if ((entry & virtualShadowFlagAllocated) != 0u) {
            const uint physicalPageIndex = entry & virtualShadowPhysicalPageIndexMask;
            physicalPageMetadata[physicalPageIndex].y = currentFrameIndex;
            if ((entry & virtualShadowFlagDirty) != 0u || (entry & virtualShadowFlagValidDepth) == 0u) {
                InterlockedOr(sharedNeedDirtyExistingBitmask[wordIndex], bitMask);
            } else {
                InterlockedAdd(sharedCachedHitPageCount, 1u);
            }
        } else {
            InterlockedOr(sharedNeedAllocateBitmask[wordIndex], bitMask);
        }
    }

    // Step 2: Parallel scan of all 1,024 physical page metadata slots (4 slots per thread).
    [unroll]
    for (uint strideIndex = 0u; strideIndex < 4u; ++strideIndex) {
        const uint physicalPageIndex = strideIndex * 256u + laneIndex;
        const uint ownerSlot = physicalPageMetadata[physicalPageIndex].x;
        if (ownerSlot == virtualShadowInvalidVirtualSlot) {
            InterlockedOr(sharedFreePhysicalBitmask[physicalPageIndex >> 5u], 1u << (physicalPageIndex & 31u));
        } else {
            InterlockedAdd(sharedInitialAllocatedPhysicalCount, 1u);
        }
    }
    GroupMemoryBarrierWithGroupSync();

    // Step 3: Deterministic coarse-to-fine allocation & dirty job emission in thread 0 (zero atomic order races!).
    if (laneIndex != 0u) {
        return;
    }

    uint renderedDirtyPageCount = 0u;
    uint allocatedPhysicalCount = sharedInitialAllocatedPhysicalCount;
    uint evictedPhysicalCount = 0u;
    uint deferredBudgetCount = 0u;

    // 3a. Re-render already-allocated dirty pages first (zero evictions needed), coarse-to-fine.
    for (int level = int(virtualShadowClipmapLevelCount) - 1; level >= 0; --level) {
        const uint baseWordIndex = uint(level) * (virtualShadowPagesPerClipmapLevel / 32u);
        for (uint localWord = 0u; localWord < (virtualShadowPagesPerClipmapLevel / 32u); ++localWord) {
            uint wordMask = sharedNeedDirtyExistingBitmask[baseWordIndex + localWord];
            while (wordMask != 0u) {
                const uint bitIndex = firstbitlow(wordMask);
                wordMask &= (wordMask - 1u);
                const uint virtualSlotIndex = (baseWordIndex + localWord) * 32u + bitIndex;
                if (renderedDirtyPageCount >= maximumDirtyPagesThisFrame) {
                    ++deferredBudgetCount;
                    continue;
                }
                const uint existingEntry = virtualPageTable[virtualSlotIndex];
                const uint physicalPageIndex = existingEntry & virtualShadowPhysicalPageIndexMask;
                const int2 globalPageCoordinate = virtualPageGlobalCoordinates[virtualSlotIndex];
                dirtyPageWorkList[renderedDirtyPageCount++] =
                    buildDirtyPageJob(virtualSlotIndex, physicalPageIndex, globalPageCoordinate, uint(level));
                virtualPageTable[virtualSlotIndex] =
                    (existingEntry & ~virtualShadowFlagDirty) | virtualShadowFlagValidDepth;
                physicalPageMetadata[physicalPageIndex] =
                    uint4(virtualSlotIndex, currentFrameIndex, virtualShadowFlagAllocated | virtualShadowFlagValidDepth,
                          0u);
            }
        }
    }

    // 3b. Allocate newly requested pages coarse-to-fine so coarse fallback coverage is guaranteed under budget caps.
    for (int level = int(virtualShadowClipmapLevelCount) - 1; level >= 0; --level) {
        const uint baseWordIndex = uint(level) * (virtualShadowPagesPerClipmapLevel / 32u);
        const int2 minimumPageCoordinate = virtualShadowUniforms.clipmapMinimumPageAndReserved[level].xy;
        for (uint localWord = 0u; localWord < (virtualShadowPagesPerClipmapLevel / 32u); ++localWord) {
            uint wordMask = sharedNeedAllocateBitmask[baseWordIndex + localWord];
            while (wordMask != 0u) {
                const uint bitIndex = firstbitlow(wordMask);
                wordMask &= (wordMask - 1u);
                const uint virtualSlotIndex = (baseWordIndex + localWord) * 32u + bitIndex;
                if (renderedDirtyPageCount >= maximumDirtyPagesThisFrame) {
                    ++deferredBudgetCount;
                    continue;
                }
                uint physicalPageIndex = 0u;
                bool acquiredPhysicalPage = popLowestFreePhysicalPage(physicalPageIndex);
                if (acquiredPhysicalPage) {
                    ++allocatedPhysicalCount;
                } else {
                    acquiredPhysicalPage =
                        evictOldestLeastRecentlyUsedPhysicalPage(currentFrameIndex, physicalPageIndex);
                    if (acquiredPhysicalPage) {
                        ++evictedPhysicalCount;
                    }
                }
                if (!acquiredPhysicalPage) {
                    ++deferredBudgetCount;
                    continue;
                }
                const uint localSlotIndex = virtualSlotIndex - uint(level) * virtualShadowPagesPerClipmapLevel;
                const uint tableColumn = localSlotIndex % virtualShadowPagesPerClipmapSide;
                const uint tableRow = localSlotIndex / virtualShadowPagesPerClipmapSide;
                const int2 globalPageCoordinate =
                    resolveExpectedGlobalPageCoordinate(minimumPageCoordinate, tableColumn, tableRow);
                virtualPageGlobalCoordinates[virtualSlotIndex] = globalPageCoordinate;
                virtualPageTable[virtualSlotIndex] =
                    (physicalPageIndex & virtualShadowPhysicalPageIndexMask) | virtualShadowFlagAllocated |
                    virtualShadowFlagRequested | virtualShadowFlagValidDepth;
                physicalPageMetadata[physicalPageIndex] =
                    uint4(virtualSlotIndex, currentFrameIndex, virtualShadowFlagAllocated | virtualShadowFlagValidDepth,
                          0u);
                dirtyPageWorkList[renderedDirtyPageCount++] =
                    buildDirtyPageJob(virtualSlotIndex, physicalPageIndex, globalPageCoordinate, uint(level));
            }
        }
    }

    // Step 4: Publish exact frame telemetry and indirect command arguments.
    indirectDrawAndCounters[virtualShadowCounterRequestedWord] = sharedRequestedPageCount;
    indirectDrawAndCounters[virtualShadowCounterCachedHitWord] = sharedCachedHitPageCount;
    indirectDrawAndCounters[virtualShadowCounterRenderedDirtyWord] = renderedDirtyPageCount;
    indirectDrawAndCounters[virtualShadowCounterAllocatedPhysicalWord] = allocatedPhysicalCount;
    indirectDrawAndCounters[virtualShadowCounterEvictedPhysicalWord] = evictedPhysicalCount;
    indirectDrawAndCounters[virtualShadowCounterDeferredBudgetWord] = deferredBudgetCount;
    indirectDrawAndCounters[virtualShadowCounterFrameIndexWord] = currentFrameIndex;

    // Indirect draw command for clearing dirty physical pages (6 vertices per quad x renderedDirtyPageCount).
    indirectDrawAndCounters[virtualShadowClearIndirectDrawWordOffset + 0u] = 6u;
    indirectDrawAndCounters[virtualShadowClearIndirectDrawWordOffset + 1u] = renderedDirtyPageCount;
    indirectDrawAndCounters[virtualShadowClearIndirectDrawWordOffset + 2u] = 0u;
    indirectDrawAndCounters[virtualShadowClearIndirectDrawWordOffset + 3u] = 0u;

    // Indirect compute dispatch for per-page terrain patch culling (1 workgroup per dirty page -> 0 on warm frames!).
    indirectDrawAndCounters[virtualShadowCullIndirectDispatchWordOffset + 0u] = renderedDirtyPageCount;
    indirectDrawAndCounters[virtualShadowCullIndirectDispatchWordOffset + 1u] = 1u;
    indirectDrawAndCounters[virtualShadowCullIndirectDispatchWordOffset + 2u] = 1u;

    // Initialize indirect indexed draw command for dirty-page terrain rasterization (576 indices per quadtree patch).
    indirectDrawAndCounters[virtualShadowTerrainIndirectDrawWordOffset + 0u] = 576u;
    indirectDrawAndCounters[virtualShadowTerrainIndirectDrawWordOffset + 1u] = 0u;
    indirectDrawAndCounters[virtualShadowTerrainIndirectDrawWordOffset + 2u] = 0u;
    indirectDrawAndCounters[virtualShadowTerrainIndirectDrawWordOffset + 3u] = 0u;
    indirectDrawAndCounters[virtualShadowTerrainIndirectDrawWordOffset + 4u] = 0u;
}
