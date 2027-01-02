// Deterministic single-workgroup quadtree root seeder and 2-tier Hillis-Steele prefix-sum compaction/scatter pass
// (100% warp-order-independent split allocation, child ordering, and leaf emission even at full budget saturation;
// zero InterlockedAdd atomics anywhere in the quadtree pipeline).
#include "adaptive-terrain/AdaptiveTerrainShared.slang"

#ifdef DERIVEAN_DXIL
ByteAddressBuffer inputQuadtreeNodes : register(t0, space0);
ByteAddressBuffer nodeDecisions : register(t1, space0);
RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> outputQuadtreeNodes : register(u0, space1);
RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes : register(u1, space1);
RWStructuredBuffer<uint> quadtreeCounters : register(u2, space1);
ConstantBuffer<AdaptiveTerrainSubdivideUniforms> subdivideUniforms : register(b0, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<AdaptiveTerrainSubdivideUniforms> subdivideUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<AdaptiveTerrainQuadtreeNode> inputQuadtreeNodes;
[[vk::binding(1, 0)]] StructuredBuffer<uint> nodeDecisions;
[[vk::binding(0, 1)]] RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> outputQuadtreeNodes;
[[vk::binding(1, 1)]] RWStructuredBuffer<AdaptiveTerrainQuadtreeNode> leafPatchNodes;
[[vk::binding(2, 1)]] RWStructuredBuffer<uint> quadtreeCounters;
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

    sharedScanBufferB[threadIndex] =
        sharedScanBufferA[threadIndex] + ((threadIndex >= 1u) ? sharedScanBufferA[threadIndex - 1u] : uint2(0u, 0u));
    GroupMemoryBarrierWithGroupSync();
    sharedScanBufferA[threadIndex] =
        sharedScanBufferB[threadIndex] + ((threadIndex >= 2u) ? sharedScanBufferB[threadIndex - 2u] : uint2(0u, 0u));
    GroupMemoryBarrierWithGroupSync();
    sharedScanBufferB[threadIndex] =
        sharedScanBufferA[threadIndex] + ((threadIndex >= 4u) ? sharedScanBufferA[threadIndex - 4u] : uint2(0u, 0u));
    GroupMemoryBarrierWithGroupSync();
    sharedScanBufferA[threadIndex] =
        sharedScanBufferB[threadIndex] + ((threadIndex >= 8u) ? sharedScanBufferB[threadIndex - 8u] : uint2(0u, 0u));
    GroupMemoryBarrierWithGroupSync();
    sharedScanBufferB[threadIndex] =
        sharedScanBufferA[threadIndex] + ((threadIndex >= 16u) ? sharedScanBufferA[threadIndex - 16u] : uint2(0u, 0u));
    GroupMemoryBarrierWithGroupSync();
    sharedScanBufferA[threadIndex] =
        sharedScanBufferB[threadIndex] + ((threadIndex >= 32u) ? sharedScanBufferB[threadIndex - 32u] : uint2(0u, 0u));
    GroupMemoryBarrierWithGroupSync();
    sharedScanBufferB[threadIndex] =
        sharedScanBufferA[threadIndex] + ((threadIndex >= 64u) ? sharedScanBufferA[threadIndex - 64u] : uint2(0u, 0u));
    GroupMemoryBarrierWithGroupSync();
    sharedScanBufferA[threadIndex] =
        sharedScanBufferB[threadIndex] + ((threadIndex >= 128u) ? sharedScanBufferB[threadIndex - 128u] : uint2(0u, 0u));
    GroupMemoryBarrierWithGroupSync();

    totalCountsOut = sharedScanBufferA[compactWorkgroupThreadCount - 1u];
    const uint2 exclusivePrefix = (threadIndex > 0u) ? sharedScanBufferA[threadIndex - 1u] : uint2(0u, 0u);
    GroupMemoryBarrierWithGroupSync();
    return exclusivePrefix;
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
            [unroll]
            for (uint slotIndex = 6u; slotIndex < 64u; ++slotIndex) {
                quadtreeCounters[slotIndex] = 0u;
            }
            quadtreeCounters[adaptiveTerrainPerLevelWrittenCapacityWordOffset] = adaptiveTerrainRootNodeCount;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 1u] = 1u;
            quadtreeCounters[adaptiveTerrainIndirectDispatchWordOffset + 2u] = 1u;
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

    // Stage 1: Load 16 decisions per thread into one packed 32-bit word and count priority vs normal split requests.
    uint packedLocalDecisions = 0u;
    uint localPrioritySplitCount = 0u;
    uint localNormalSplitCount = 0u;
    const uint sliceStart = threadIndex * maximumItemsPerCompactThread;
    for (uint localOffset = 0u; localOffset < maximumItemsPerCompactThread; ++localOffset) {
        const uint nodeIndex = sliceStart + localOffset;
        uint decision = adaptiveTerrainDecisionCulled;
        if (nodeIndex < activeInputCount) {
            decision = loadCompactNodeDecision(nodeIndex) & 3u;
        }
        packedLocalDecisions |= (decision << (localOffset * 2u));
        if (decision == adaptiveTerrainDecisionPrioritySplit) {
            ++localPrioritySplitCount;
        } else if (decision == adaptiveTerrainDecisionNormalSplit) {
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
        const uint decision = (packedLocalDecisions >> (localOffset * 2u)) & 3u;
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

    // Stage 3: Compute deterministic index-ordered output offsets for accepted children and final leaves.
    uint2 totalEmittedCounts = uint2(0u, 0u);
    const uint2 exclusiveOutputOffsets = performWorkgroupExclusiveScanPair(
        threadIndex, uint2(localAcceptedSplitCount, localFinalLeafCount), totalEmittedCounts);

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
                AdaptiveTerrainQuadtreeNode child00;
                child00.originEdgeAndLevel = float4(originMeters.x, originMeters.y, halfEdgeMeters, nextLevelFloat);
                AdaptiveTerrainQuadtreeNode child10;
                child10.originEdgeAndLevel =
                    float4(originMeters.x + halfEdgeMeters, originMeters.y, halfEdgeMeters, nextLevelFloat);
                AdaptiveTerrainQuadtreeNode child01;
                child01.originEdgeAndLevel =
                    float4(originMeters.x, originMeters.y + halfEdgeMeters, halfEdgeMeters, nextLevelFloat);
                AdaptiveTerrainQuadtreeNode child11;
                child11.originEdgeAndLevel = float4(
                    originMeters.x + halfEdgeMeters, originMeters.y + halfEdgeMeters, halfEdgeMeters, nextLevelFloat);
                outputQuadtreeNodes[childBaseSlot + 0u] = child00;
                outputQuadtreeNodes[childBaseSlot + 1u] = child10;
                outputQuadtreeNodes[childBaseSlot + 2u] = child01;
                outputQuadtreeNodes[childBaseSlot + 3u] = child11;
            }
            ++runningSplitOutputIndex;
        } else if ((localFinalLeafMask & bitMask) != 0u) {
            const AdaptiveTerrainQuadtreeNode node = loadCompactInputQuadtreeNode(sliceStart + localOffset);
            if (runningLeafOutputIndex < adaptiveTerrainMaximumLeafPatches) {
                leafPatchNodes[runningLeafOutputIndex] = node;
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
            quadtreeCounters[5u + currentLevel + 1u] = nextLevelNodeCount;
            quadtreeCounters[adaptiveTerrainPerLevelWrittenCapacityWordOffset + currentLevel + 1u] = nextLevelNodeCount;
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
    }
}
