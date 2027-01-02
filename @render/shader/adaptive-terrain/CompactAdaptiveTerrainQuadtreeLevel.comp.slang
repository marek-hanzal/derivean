// Cohesive deterministic single-workgroup quadtree root seeder and 2-tier Hillis-Steele prefix-sum compaction/scatter
// kernel (282 lines): warp-order-independent split allocation (32 items/thread across 8,192 queue nodes), child
// ordering, Hi-Z cull telemetry, per-level indirect dispatch command generation, and leaf morph emission.
#include "adaptive-terrain/AdaptiveTerrainShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer inputQuadtreeNodes : register(t0, space0);
ByteAddressBuffer nodeDecisions : register(t1, space0);
RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> outputQuadtreeNodes : register(u0, space1);
RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes : register(u1, space1);
RWStructuredBuffer<uint> quadtreeCounters : register(u2, space1);
RWStructuredBuffer<uint> outputIndirectDispatch : register(u3, space1);
RWStructuredBuffer<uint> secondaryIndirectDispatch : register(u4, space1);
ConstantBuffer<AdaptiveTerrainSubdivideUniforms> subdivideUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<AdaptiveTerrainSubdivideUniforms> subdivideUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<AdaptiveTerrainQuadtreeNode> inputQuadtreeNodes;
[[vk::binding(1, 0)]] StructuredBuffer<uint> nodeDecisions;
[[vk::binding(0, 1)]] RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> outputQuadtreeNodes;
[[vk::binding(1, 1)]] RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes;
[[vk::binding(2, 1)]] RWStructuredBuffer<uint> quadtreeCounters;
[[vk::binding(3, 1)]] RWStructuredBuffer<uint> outputIndirectDispatch;
[[vk::binding(4, 1)]] RWStructuredBuffer<uint> secondaryIndirectDispatch;
#endif

static const uint compactWorkgroupThreadCount = 256u;
static const uint maximumItemsPerCompactThread = adaptiveTerrainMaximumQueueNodes / compactWorkgroupThreadCount;

groupshared uint2 sharedScanBufferA[compactWorkgroupThreadCount];
groupshared uint2 sharedScanBufferB[compactWorkgroupThreadCount];

AdaptiveTerrainQuadtreeNode loadCompactInputQuadtreeNode(uint nodeIndex) {
#ifdef DERIVEAN_DXIL
    return inputQuadtreeNodes.Load<AdaptiveTerrainQuadtreeNode>(nodeIndex * 16u);
#else
    return inputQuadtreeNodes[nodeIndex];
#endif
}

uint loadCompactNodeDecision(uint nodeIndex) {
#ifdef DERIVEAN_DXIL
    return nodeDecisions.Load(nodeIndex * 4u);
#else
    return nodeDecisions[nodeIndex];
#endif
}

uint2 performWorkgroupExclusiveScanPair(uint threadIndex, uint2 localCounts, out uint2 totalCountsOut) {
    sharedScanBufferA[threadIndex] = localCounts;
    GroupMemoryBarrierWithGroupSync();

    [unroll]
    for (uint shift = 0u; shift < 8u; shift += 2u) {
        const uint strideA = 1u << shift;
        sharedScanBufferB[threadIndex] =
            sharedScanBufferA[threadIndex] + ((threadIndex >= strideA) ? sharedScanBufferA[threadIndex - strideA] : uint2(0u, 0u));
        GroupMemoryBarrierWithGroupSync();
        const uint strideB = 2u << shift;
        sharedScanBufferA[threadIndex] =
            sharedScanBufferB[threadIndex] + ((threadIndex >= strideB) ? sharedScanBufferB[threadIndex - strideB] : uint2(0u, 0u));
        GroupMemoryBarrierWithGroupSync();
    }

    totalCountsOut = sharedScanBufferA[compactWorkgroupThreadCount - 1u];
    const uint2 exclusivePrefix = (threadIndex > 0u) ? sharedScanBufferA[threadIndex - 1u] : uint2(0u, 0u);
    GroupMemoryBarrierWithGroupSync();
    return exclusivePrefix;
}

void writeIndirectDispatchSlot(RWStructuredBuffer<uint> dispatchBuffer, uint paritySlotIndex, uint evaluateGroupCountX,
                               uint compactGroupCountX) {
    const uint baseWord = paritySlotIndex * adaptiveTerrainIndirectDispatchSlotWordStride;
    dispatchBuffer[baseWord + 0u] = evaluateGroupCountX;
    dispatchBuffer[baseWord + 1u] = 1u;
    dispatchBuffer[baseWord + 2u] = 1u;
    dispatchBuffer[baseWord + 3u] = 0u;
    dispatchBuffer[baseWord + 4u] = compactGroupCountX;
    dispatchBuffer[baseWord + 5u] = 1u;
    dispatchBuffer[baseWord + 6u] = 1u;
    dispatchBuffer[baseWord + 7u] = 0u;
}

[numthreads(256, 1, 1)]
[shader("compute")]
void computeMain(uint3 groupThreadIdentifier : SV_GroupThreadID) {
    const uint threadIndex = groupThreadIdentifier.x;
    const uint passMode = subdivideUniforms.passModeLevelAndLimits.x;
    if (passMode == 0u) {
        if (threadIndex == 0u) {
            quadtreeCounters[0u] = gpuTerrainMeshletTotalIndexCount;
            quadtreeCounters[1u] = 0u;
            quadtreeCounters[2u] = 0u;
            quadtreeCounters[3u] = 0u;
            quadtreeCounters[4u] = 0u;
            quadtreeCounters[5u] = adaptiveTerrainRootNodeCount;
            for (uint slotIndex = 6u; slotIndex < adaptiveTerrainCounterWordCount; ++slotIndex) {
                quadtreeCounters[slotIndex] = 0u;
            }
            quadtreeCounters[adaptiveTerrainPerLevelWrittenCapacityWordOffset] = adaptiveTerrainRootNodeCount;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 1u] = 1u;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 2u] = 1u;
            for (uint paritySlot = 0u; paritySlot < adaptiveTerrainIndirectDispatchParitySlotCount; ++paritySlot) {
                const uint rootEvaluateGroups =
                    (paritySlot == 0u) ? ((adaptiveTerrainRootNodeCount + 63u) / 64u) : 0u;
                writeIndirectDispatchSlot(outputIndirectDispatch, paritySlot, rootEvaluateGroups,
                                          paritySlot == 0u ? 1u : 0u);
                writeIndirectDispatchSlot(secondaryIndirectDispatch, paritySlot, 0u, 0u);
            }
        }
        if (threadIndex < adaptiveTerrainRootNodeCount) {
            const uint cellEast = threadIndex % adaptiveTerrainRootGridSide;
            const uint cellSouth = threadIndex / adaptiveTerrainRootGridSide;
            const float rootEdgeMeters = adaptiveTerrainDomainSpanMeters / float(adaptiveTerrainRootGridSide);
            AdaptiveTerrainQuadtreeNode rootNode;
            rootNode.originEdgeAndLevel = float4(
                -adaptiveTerrainDomainHalfExtentMeters + float(cellEast) * rootEdgeMeters,
                -adaptiveTerrainDomainHalfExtentMeters + float(cellSouth) * rootEdgeMeters,
                rootEdgeMeters,
                0.0);
            outputQuadtreeNodes[threadIndex] = rootNode;
        }
        return;
    }

    const uint currentLevel = subdivideUniforms.passModeLevelAndLimits.y;
    const uint maximumLevel = subdivideUniforms.passModeLevelAndLimits.z;
    const uint nextLevelCapacity = subdivideUniforms.passModeLevelAndLimits.w;
    const uint recordedCapacity =
        (currentLevel == 0u) ? adaptiveTerrainRootNodeCount
                             : quadtreeCounters[adaptiveTerrainPerLevelWrittenCapacityWordOffset + currentLevel];
    const uint activeInputCount =
        min(quadtreeCounters[5u + currentLevel], min(recordedCapacity, adaptiveTerrainMaximumQueueNodes));
    uint previousEmittedLeaves = 0u;
    for (uint completedLevel = 0u; completedLevel < currentLevel; ++completedLevel) {
        previousEmittedLeaves += quadtreeCounters[adaptiveTerrainPerLevelLeafCountWordOffset + completedLevel];
    }
    const uint maximumSafeSplitsThisLevel =
        computeAdaptiveTerrainMaximumSafeSplits(activeInputCount, previousEmittedLeaves, nextLevelCapacity);
    const uint effectiveNextLevelChildCapacity = maximumSafeSplitsThisLevel * 4u;

    // Stage 1: Load 32 decisions per thread into one packed 64-bit uint2 and count splits + Hi-Z/frustum culls.
    uint2 packedLocalDecisions = uint2(0u, 0u);
    uint localPrioritySplitCount = 0u;
    uint localNormalSplitCount = 0u;
    uint localHiZCulledCount = 0u;
    uint localFrustumCulledCount = 0u;
    const uint sliceStart = threadIndex * maximumItemsPerCompactThread;
    for (uint localOffset = 0u; localOffset < maximumItemsPerCompactThread; ++localOffset) {
        const uint nodeIndex = sliceStart + localOffset;
        uint packedDecision = adaptiveTerrainDecisionCulled;
        if (nodeIndex < activeInputCount) {
            const uint decisionCode = loadCompactNodeDecision(nodeIndex) & 0xFFu;
            if (decisionCode == adaptiveTerrainDecisionHiZCulled) {
                ++localHiZCulledCount;
            } else if (decisionCode == adaptiveTerrainDecisionCulled) {
                ++localFrustumCulledCount;
            } else {
                packedDecision = decisionCode & 3u;
            }
        }
        if (localOffset < 16u) {
            packedLocalDecisions.x |= (packedDecision << (localOffset * 2u));
        } else {
            packedLocalDecisions.y |= (packedDecision << ((localOffset - 16u) * 2u));
        }
        if (packedDecision == adaptiveTerrainDecisionPrioritySplit) {
            ++localPrioritySplitCount;
        } else if (packedDecision == adaptiveTerrainDecisionNormalSplit) {
            ++localNormalSplitCount;
        }
    }

    uint2 totalSplitRequests = uint2(0u, 0u);
    const uint2 exclusiveSplitRequestRanks = performWorkgroupExclusiveScanPair(
        threadIndex, uint2(localPrioritySplitCount, localNormalSplitCount), totalSplitRequests);

    // Stage 2: Allocate split capacity deterministically (observer priority splits first, then normal splits by index).
    const uint acceptedPriorityBudget = min(totalSplitRequests.x, maximumSafeSplitsThisLevel);
    const uint remainingNormalSplitBudget =
        (maximumSafeSplitsThisLevel > acceptedPriorityBudget) ? (maximumSafeSplitsThisLevel - acceptedPriorityBudget) : 0u;

    uint localAcceptedSplitMask = 0u;
    uint localFinalLeafMask = 0u;
    uint localAcceptedSplitCount = 0u;
    uint localFinalLeafCount = 0u;
    uint runningPriorityRank = exclusiveSplitRequestRanks.x;
    uint runningNormalRank = exclusiveSplitRequestRanks.y;
    for (uint localOffset = 0u; localOffset < maximumItemsPerCompactThread; ++localOffset) {
        const uint decision =
            ((localOffset < 16u) ? (packedLocalDecisions.x >> (localOffset * 2u))
                                 : (packedLocalDecisions.y >> ((localOffset - 16u) * 2u))) &
            3u;
        if (decision == adaptiveTerrainDecisionCulled) {
            continue;
        }
        bool acceptedSplit = false;
        if (decision == adaptiveTerrainDecisionPrioritySplit) {
            acceptedSplit = (runningPriorityRank < acceptedPriorityBudget);
            ++runningPriorityRank;
        } else if (decision == adaptiveTerrainDecisionNormalSplit) {
            acceptedSplit = (runningNormalRank < remainingNormalSplitBudget);
            ++runningNormalRank;
        }
        if (acceptedSplit) {
            localAcceptedSplitMask |= (1u << localOffset);
            ++localAcceptedSplitCount;
        } else {
            localFinalLeafMask |= (1u << localOffset);
            ++localFinalLeafCount;
        }
    }

    // Stage 3: Compute deterministic index-ordered output offsets for accepted children, final leaves, and cull counts.
    uint2 totalEmittedCounts = uint2(0u, 0u);
    const uint2 exclusiveOutputOffsets = performWorkgroupExclusiveScanPair(
        threadIndex, uint2(localAcceptedSplitCount, localFinalLeafCount), totalEmittedCounts);
    uint2 totalCulledCounts = uint2(0u, 0u);
    performWorkgroupExclusiveScanPair(threadIndex, uint2(localHiZCulledCount, localFrustumCulledCount),
                                      totalCulledCounts);

    uint runningSplitOutputIndex = exclusiveOutputOffsets.x;
    uint runningLeafOutputIndex = previousEmittedLeaves + exclusiveOutputOffsets.y;
    for (uint localOffset = 0u; localOffset < maximumItemsPerCompactThread; ++localOffset) {
        const uint bitMask = 1u << localOffset;
        if ((localAcceptedSplitMask & bitMask) != 0u) {
            const AdaptiveTerrainQuadtreeNode node = loadCompactInputQuadtreeNode(sliceStart + localOffset);
            const float2 originMeters = node.originEdgeAndLevel.xy;
            const float halfEdgeMeters = node.originEdgeAndLevel.z * 0.5;
            const float nextLevelFloat = float(currentLevel + 1u);
            const uint childBaseSlot = runningSplitOutputIndex * 4u;
            if (childBaseSlot + 4u <= effectiveNextLevelChildCapacity) {
                AdaptiveTerrainQuadtreeNode child00, child10, child01, child11;
                child00.originEdgeAndLevel = float4(originMeters.x, originMeters.y, halfEdgeMeters, nextLevelFloat);
                child10.originEdgeAndLevel =
                    float4(originMeters.x + halfEdgeMeters, originMeters.y, halfEdgeMeters, nextLevelFloat);
                child01.originEdgeAndLevel =
                    float4(originMeters.x, originMeters.y + halfEdgeMeters, halfEdgeMeters, nextLevelFloat);
                child11.originEdgeAndLevel = float4(
                    originMeters.x + halfEdgeMeters, originMeters.y + halfEdgeMeters, halfEdgeMeters, nextLevelFloat);
                outputQuadtreeNodes[childBaseSlot + 0u] = child00;
                outputQuadtreeNodes[childBaseSlot + 1u] = child10;
                outputQuadtreeNodes[childBaseSlot + 2u] = child01;
                outputQuadtreeNodes[childBaseSlot + 3u] = child11;
            }
            ++runningSplitOutputIndex;
        } else if ((localFinalLeafMask & bitMask) != 0u) {
            AdaptiveTerrainQuadtreeNode leafNode = loadCompactInputQuadtreeNode(sliceStart + localOffset);
            const uint leafQuantizedMorph = (loadCompactNodeDecision(sliceStart + localOffset) >> 8u) & 0xFFu;
            leafNode.originEdgeAndLevel.w = float(currentLevel) + float(leafQuantizedMorph) * (1.0 / 256.0);
            if (runningLeafOutputIndex < adaptiveTerrainMaximumLeafPatches) {
                leafPatchNodes[runningLeafOutputIndex] = leafNode;
            }
            ++runningLeafOutputIndex;
        }
    }

    if (threadIndex == 0u) {
        const uint totalAcceptedSplits = totalEmittedCounts.x;
        const uint totalFinalLeaves = totalEmittedCounts.y;
        const uint requestedSplits = totalSplitRequests.x + totalSplitRequests.y;
        const uint rejectedSplits = (requestedSplits > totalAcceptedSplits) ? (requestedSplits - totalAcceptedSplits) : 0u;
        const uint nextLevelNodeCount = totalAcceptedSplits * 4u;
        if (currentLevel < maximumLevel) {
            const uint nextLevel = currentLevel + 1u;
            quadtreeCounters[5u + nextLevel] = nextLevelNodeCount;
            quadtreeCounters[adaptiveTerrainPerLevelWrittenCapacityWordOffset + nextLevel] = nextLevelNodeCount;
            writeIndirectDispatchSlot(outputIndirectDispatch, nextLevel >> 1u, (nextLevelNodeCount + 63u) / 64u,
                                      nextLevelNodeCount > 0u ? 1u : 0u);
        }
        quadtreeCounters[adaptiveTerrainPerLevelLeafCountWordOffset + currentLevel] = totalFinalLeaves;
        const uint clampedTotalLeafCount =
            min(previousEmittedLeaves + totalFinalLeaves, adaptiveTerrainMaximumLeafPatches);
        quadtreeCounters[1u] = clampedTotalLeafCount;
        quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset] = clampedTotalLeafCount;
        quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 1u] = 1u;
        quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 2u] = 1u;
        quadtreeCounters[adaptiveTerrainTotalAcceptedSplitsWordOffset] += totalAcceptedSplits;
        quadtreeCounters[adaptiveTerrainSaturatedSplitRejectionsWordOffset] += rejectedSplits;
        quadtreeCounters[adaptiveTerrainHiZCulledCountWordOffset] += totalCulledCounts.x;
        quadtreeCounters[adaptiveTerrainFrustumCulledCountWordOffset] += totalCulledCounts.y;
    }
}
