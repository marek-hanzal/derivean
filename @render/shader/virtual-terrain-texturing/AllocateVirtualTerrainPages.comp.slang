// Pass 3 of Sparse Virtual Terrain Texturing: deterministic single-workgroup persistent predictive-LRU page allocator.
// Refreshes cache-hit MRU timestamps, guards pending BC7 upload slots against premature eviction, allocates free or
// trailing-first LRU physical pages coarse-to-fine prioritizing safety-bubble and velocity+view forward pages when
// progressive budget is contested, and emits indirect Bake + BC7 Compression dispatch arguments (0 workgroups on warm
// frames). Cohesive single-pass allocator (350 lines).
#include "virtual-terrain-texturing/VirtualTerrainPredictivePriority.slang"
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
groupshared uint sharedTelemetryCounters[4];

bool acquireFreeOrPredictiveLeastRecentlyUsedPhysicalPage(
    uint currentFrameIndex, VirtualTerrainPredictiveEllipsoid predictiveEllipsoid, float2 observerChartEastSouthMeters,
    inout uint allocatedPhysicalCountInOut, inout uint evictedPhysicalCountInOut, out uint physicalPageIndexOut) {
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

    float highestEvictionScore = -1.0;
    uint victimPageIndex = virtualTerrainInvalidVirtualSlot;
    const float halfClipmapSidePages = 0.5 * float(virtualTerrainPagesPerClipmapSide);
    [loop]
    for (uint candidateIndex = 0u; candidateIndex < virtualTerrainPhysicalPoolPageCount; ++candidateIndex) {
        const uint4 metadata = physicalPageMetadata[candidateIndex];
        if (metadata.x == virtualTerrainInvalidVirtualSlot || metadata.x == virtualTerrainOrphanPendingSlot ||
            (metadata.z & virtualTerrainFlagPendingUpload) != 0u || metadata.y >= currentFrameIndex) {
            continue;
        }
        const uint ownerSlotIndex = min(metadata.x, virtualTerrainTotalVirtualPageCount - 1u);
        const uint ownerLevel = min(ownerSlotIndex / virtualTerrainPagesPerClipmapLevel,
                                    virtualTerrainClipmapLevelCount - 1u);
        const float ownerPageWorldSizeMeters = virtualTerrainUniforms.clipmapLevelMetrics[ownerLevel].x;
        const float2 ownerPageCenterMeters =
            computeVirtualTerrainPageCenterChartMeters(virtualPageGlobalCoordinates[ownerSlotIndex],
                                                       ownerPageWorldSizeMeters);
        const float evictionUrgency = evaluateVirtualTerrainPredictiveEvictionUrgency(
            predictiveEllipsoid, observerChartEastSouthMeters, ownerPageCenterMeters,
            halfClipmapSidePages * ownerPageWorldSizeMeters);
        const float candidateEvictionScore = float(currentFrameIndex - metadata.y) * evictionUrgency;
        if (victimPageIndex == virtualTerrainInvalidVirtualSlot || candidateEvictionScore > highestEvictionScore) {
            highestEvictionScore = candidateEvictionScore;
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
            ~(virtualTerrainFlagAllocated | virtualTerrainFlagDirty | virtualTerrainFlagResident |
              virtualTerrainFlagPendingUpload);
    }
    physicalPageMetadata[victimPageIndex] = uint4(virtualTerrainInvalidVirtualSlot, 0u, 0u, 0u);
    ++evictedPhysicalCountInOut;
    physicalPageIndexOut = victimPageIndex;
    return true;
}

void enqueueVirtualTerrainBakeJob(uint jobSlot, uint virtualSlotIndex, uint physicalPageIndex, int2 globalPage,
                                  uint clipmapLevel, bool compressedScratchMode) {
    const float4 levelMetrics = virtualTerrainUniforms.clipmapLevelMetrics[clipmapLevel];
    const uint physicalColumn = physicalPageIndex % virtualTerrainPhysicalAtlasColumns;
    const uint physicalRow = physicalPageIndex / virtualTerrainPhysicalAtlasColumns;
    const uint packedLevelAndFlags = clipmapLevel | (compressedScratchMode ? virtualTerrainJobFlagCompressedScratch : 0u);
    VirtualTerrainDirtyPageJob job;
    job.pageChartOriginAndTexelMeters = float4(
        float(globalPage.x) * levelMetrics.x,
        float(globalPage.y) * levelMetrics.x,
        levelMetrics.y,
        levelMetrics.x);
    job.physicalTileAndVirtualSlot = uint4(physicalColumn, physicalRow, virtualSlotIndex, packedLevelAndFlags);
    dirtyPageWorkList[jobSlot] = job;
    if (compressedScratchMode && jobSlot < virtualTerrainCompressedBatchPageCapacity) {
        indirectDispatchAndCounters[virtualTerrainCompressedJobMetadataWordOffset + jobSlot] =
            (physicalPageIndex & 0xFFFFu) | (virtualSlotIndex << 16u);
    }
}

int2 resolvePendingSlotGlobalPageCoordinate(uint phase, uint slotIndex, uint clipmapLevel, int2 minimumWindowPage) {
    if (phase == 0u) {
        return virtualPageGlobalCoordinates[slotIndex];
    }
    const uint localIndex = slotIndex - clipmapLevel * virtualTerrainPagesPerClipmapLevel;
    const uint tableColumn = localIndex & (virtualTerrainPagesPerClipmapSide - 1u);
    const uint tableRow = localIndex / virtualTerrainPagesPerClipmapSide;
    return computeExpectedVirtualTerrainGlobalPage(minimumWindowPage, tableColumn, tableRow);
}

bool schedulePendingVirtualTerrainSlot(uint phase, uint slotIndex, uint clipmapLevel, int2 minimumWindowPage,
                                       uint frameIndex, bool compressedMode,
                                       VirtualTerrainPredictiveEllipsoid predictiveEllipsoid,
                                       float2 observerChartEastSouthMeters, inout uint bakedDirtyCountInOut,
                                       inout uint allocatedPhysicalCountInOut, inout uint evictedPhysicalCountInOut) {
    if (phase == 0u) {
        const uint existingWord = virtualPageTable[slotIndex];
        const uint physicalIndex = existingWord & virtualTerrainPhysicalPageIndexMask;
        const int2 globalPage = virtualPageGlobalCoordinates[slotIndex];
        enqueueVirtualTerrainBakeJob(bakedDirtyCountInOut++, slotIndex, physicalIndex, globalPage, clipmapLevel,
                                     compressedMode);
        const uint nextFlags =
            (existingWord & ~virtualTerrainFlagDirty) |
            (compressedMode ? virtualTerrainFlagPendingUpload : virtualTerrainFlagResident);
        virtualPageTable[slotIndex] = nextFlags;
        physicalPageMetadata[physicalIndex] = uint4(
            slotIndex, frameIndex,
            virtualTerrainFlagAllocated | (nextFlags & (virtualTerrainFlagResident | virtualTerrainFlagPendingUpload)),
            frameIndex);
        return true;
    }

    uint physicalIndex = 0u;
    if (!acquireFreeOrPredictiveLeastRecentlyUsedPhysicalPage(
            frameIndex, predictiveEllipsoid, observerChartEastSouthMeters, allocatedPhysicalCountInOut,
            evictedPhysicalCountInOut, physicalIndex)) {
        return false;
    }
    const int2 globalPage = resolvePendingSlotGlobalPageCoordinate(phase, slotIndex, clipmapLevel, minimumWindowPage);
    virtualPageGlobalCoordinates[slotIndex] = globalPage;
    const uint residencyFlag = compressedMode ? virtualTerrainFlagPendingUpload : virtualTerrainFlagResident;
    virtualPageTable[slotIndex] = (physicalIndex & virtualTerrainPhysicalPageIndexMask) | virtualTerrainFlagAllocated |
                                  virtualTerrainFlagRequested | residencyFlag;
    physicalPageMetadata[physicalIndex] =
        uint4(slotIndex, frameIndex, virtualTerrainFlagAllocated | residencyFlag, frameIndex);
    enqueueVirtualTerrainBakeJob(bakedDirtyCountInOut++, slotIndex, physicalIndex, globalPage, clipmapLevel,
                                 compressedMode);
    return true;
}

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 localThread : SV_GroupThreadID) {
    const uint lane = localThread.x;
    const uint frameIndex = virtualTerrainUniforms.frameAndBudgetParameters.x;
    const bool compressedMode =
        (virtualTerrainUniforms.frameAndBudgetParameters.z & virtualTerrainControlFlagCompressedAtlas) != 0u;
    const uint maximumBatchPages =
        compressedMode ? virtualTerrainCompressedBatchPageCapacity : virtualTerrainMaximumDirtyPagesPerFrame;
    const uint bakeBudget = min(virtualTerrainUniforms.frameAndBudgetParameters.y, maximumBatchPages);

    if (lane < virtualBitmaskWords) {
        sharedPendingRebakeMask[lane] = 0u;
        sharedPendingAllocationMask[lane] = 0u;
    }
    if (lane < physicalBitmaskWords) {
        sharedUnusedPhysicalMask[lane] = 0u;
    }
    if (lane < 4u) {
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
            const bool isPendingUpload = (pageWord & virtualTerrainFlagPendingUpload) != 0u;
            const bool isResident = (pageWord & virtualTerrainFlagResident) != 0u;
            if (isPendingUpload) {
                InterlockedAdd(sharedTelemetryCounters[isResident ? 1u : 3u], 1u);
            } else if ((pageWord & virtualTerrainFlagDirty) != 0u || !isResident) {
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

    const VirtualTerrainPredictiveEllipsoid predictiveEllipsoid =
        unpackVirtualTerrainPredictiveEllipsoid(virtualTerrainUniforms);
    const float2 observerChartEastSouthMeters = virtualTerrainUniforms.observerChartAndRangeMeters.xy;
    const float halfClipmapSidePages = 0.5 * float(virtualTerrainPagesPerClipmapSide);

    uint bakedDirtyCount = 0u;
    uint allocatedPhysicalCount = sharedTelemetryCounters[2];
    uint evictedPhysicalCount = 0u;
    uint deferredBudgetCount = sharedTelemetryCounters[3];

    // Prioritize dirty already-allocated pages coarse-to-fine, then allocate newly requested pages coarse-to-fine.
    for (uint phase = 0u; phase < 2u; ++phase) {
        for (int level = int(virtualTerrainClipmapLevelCount) - 1; level >= 0; --level) {
            const uint clipmapLevel = uint(level);
            const uint firstWord = clipmapLevel * wordsPerClipmapLevel;
            const int2 minimumWindowPage = virtualTerrainUniforms.clipmapMinimumPageAndReserved[clipmapLevel].xy;
            uint levelPendingWords[wordsPerClipmapLevel];
            uint levelPendingCount = 0u;
            [unroll]
            for (uint offsetWord = 0u; offsetWord < wordsPerClipmapLevel; ++offsetWord) {
                const uint wordBits = (phase == 0u) ? sharedPendingRebakeMask[firstWord + offsetWord]
                                                    : sharedPendingAllocationMask[firstWord + offsetWord];
                levelPendingWords[offsetWord] = wordBits;
                levelPendingCount += countbits(wordBits);
            }
            if (levelPendingCount == 0u) {
                continue;
            }
            if (bakedDirtyCount >= bakeBudget) {
                deferredBudgetCount += levelPendingCount;
                continue;
            }
            const uint remainingBudget = bakeBudget - bakedDirtyCount;
            if (levelPendingCount <= remainingBudget) {
                for (uint offsetWord = 0u; offsetWord < wordsPerClipmapLevel; ++offsetWord) {
                    uint pendingBits = levelPendingWords[offsetWord];
                    while (pendingBits != 0u) {
                        const uint bitIndex = firstbitlow(pendingBits);
                        pendingBits &= (pendingBits - 1u);
                        const uint slotIndex = (firstWord + offsetWord) * 32u + bitIndex;
                        if (!schedulePendingVirtualTerrainSlot(
                                phase, slotIndex, clipmapLevel, minimumWindowPage, frameIndex, compressedMode,
                                predictiveEllipsoid, observerChartEastSouthMeters, bakedDirtyCount,
                                allocatedPhysicalCount, evictedPhysicalCount)) {
                            ++deferredBudgetCount;
                        }
                    }
                }
            } else {
                const float pageWorldSizeMeters = virtualTerrainUniforms.clipmapLevelMetrics[clipmapLevel].x;
                const float levelHalfSpanMeters = halfClipmapSidePages * pageWorldSizeMeters;
                uint remainingInLevel = levelPendingCount;
                while (remainingInLevel > 0u && bakedDirtyCount < bakeBudget) {
                    uint bestWordOffset = 0u;
                    uint bestBitIndex = 0u;
                    float bestPriorityCost = 1.0e30;
                    bool foundCandidate = false;
                    for (uint offsetWord = 0u; offsetWord < wordsPerClipmapLevel; ++offsetWord) {
                        uint pendingBits = levelPendingWords[offsetWord];
                        while (pendingBits != 0u) {
                            const uint bitIndex = firstbitlow(pendingBits);
                            pendingBits &= (pendingBits - 1u);
                            const uint candidateSlotIndex = (firstWord + offsetWord) * 32u + bitIndex;
                            const int2 candidateGlobalPage = resolvePendingSlotGlobalPageCoordinate(
                                phase, candidateSlotIndex, clipmapLevel, minimumWindowPage);
                            const float2 candidateCenterMeters = computeVirtualTerrainPageCenterChartMeters(
                                candidateGlobalPage, pageWorldSizeMeters);
                            const float candidateCost = evaluateVirtualTerrainPredictivePriorityCost(
                                predictiveEllipsoid, observerChartEastSouthMeters, candidateCenterMeters,
                                levelHalfSpanMeters);
                            if (!foundCandidate || candidateCost < bestPriorityCost) {
                                foundCandidate = true;
                                bestPriorityCost = candidateCost;
                                bestWordOffset = offsetWord;
                                bestBitIndex = bitIndex;
                            }
                        }
                    }
                    if (!foundCandidate) {
                        break;
                    }
                    levelPendingWords[bestWordOffset] &= ~(1u << bestBitIndex);
                    --remainingInLevel;
                    const uint selectedSlotIndex = (firstWord + bestWordOffset) * 32u + bestBitIndex;
                    if (!schedulePendingVirtualTerrainSlot(
                            phase, selectedSlotIndex, clipmapLevel, minimumWindowPage, frameIndex, compressedMode,
                            predictiveEllipsoid, observerChartEastSouthMeters, bakedDirtyCount, allocatedPhysicalCount,
                            evictedPhysicalCount)) {
                        ++deferredBudgetCount;
                    }
                }
                deferredBudgetCount += remainingInLevel;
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

    // Emit indirect compute dispatch arguments for Bake (16, 16, bakedDirtyCount) and BC7 Compress (4, 4, 2*bakedDirtyCount).
    indirectDispatchAndCounters[virtualTerrainBakeIndirectDispatchWordOffset + 0u] =
        (bakedDirtyCount > 0u) ? (virtualTerrainPageResolutionTexels / 8u) : 0u;
    indirectDispatchAndCounters[virtualTerrainBakeIndirectDispatchWordOffset + 1u] =
        (bakedDirtyCount > 0u) ? (virtualTerrainPageResolutionTexels / 8u) : 1u;
    indirectDispatchAndCounters[virtualTerrainBakeIndirectDispatchWordOffset + 2u] =
        (bakedDirtyCount > 0u) ? bakedDirtyCount : 1u;

    const bool dispatchCompress = compressedMode && (bakedDirtyCount > 0u);
    indirectDispatchAndCounters[virtualTerrainCompressIndirectDispatchWordOffset + 0u] =
        dispatchCompress ? (virtualTerrainPageBlocksPerSide / 8u) : 0u;
    indirectDispatchAndCounters[virtualTerrainCompressIndirectDispatchWordOffset + 1u] =
        dispatchCompress ? (virtualTerrainPageBlocksPerSide / 8u) : 1u;
    indirectDispatchAndCounters[virtualTerrainCompressIndirectDispatchWordOffset + 2u] =
        dispatchCompress ? (bakedDirtyCount * 2u) : 1u;
}
