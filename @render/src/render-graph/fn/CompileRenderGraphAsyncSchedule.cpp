// Cohesive FrameGraph Async Compute Overlap Schedule Compiler (317 lines): derives exact RAW/WAR/WAW and explicit DAG
// edges, computes topological execution waves overlapping independent AsyncCompute passes with FIFO Graphics passes,
// coalesces intra-wave compute batches to minimize pipeline barriers, derives cross-queue sync points, and validates
// strictly zero unresolved hazards.
#include "render-graph/fn/CompileRenderGraphAsyncSchedule.hpp"

#include "render-graph/fn/DeriveRenderGraphHazardEdges.hpp"
#include "render-graph/fn/ValidateRenderGraphAsyncSchedule.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <flat_map>
#include <queue>
#include <vector>

namespace derivean::render::renderGraph {
namespace {

struct DirectedAdjacencyGraph {
    std::vector<std::vector<std::uint32_t>> outgoingOrdinals{};
    std::vector<std::vector<std::uint32_t>> incomingOrdinals{};
    std::vector<std::uint32_t> incomingDegree{};

    explicit DirectedAdjacencyGraph(std::size_t nodeCount)
        : outgoingOrdinals(nodeCount), incomingOrdinals(nodeCount), incomingDegree(nodeCount, 0U) {
    }

    void addUniqueEdge(std::uint32_t sourceOrdinal, std::uint32_t targetOrdinal) {
        auto& outgoing = outgoingOrdinals[sourceOrdinal];
        if (std::ranges::find(outgoing, targetOrdinal) != outgoing.end()) {
            return;
        }
        outgoing.push_back(targetOrdinal);
        incomingOrdinals[targetOrdinal].push_back(sourceOrdinal);
        ++incomingDegree[targetOrdinal];
    }
};

[[nodiscard]] bool computeTopologicalOrder(const DirectedAdjacencyGraph& adjacencyGraph,
                                           std::vector<std::uint32_t>& topologicalOrdinalsOut) {
    const std::size_t nodeCount = adjacencyGraph.incomingDegree.size();
    std::vector<std::uint32_t> remainingIncomingDegree = adjacencyGraph.incomingDegree;
    std::priority_queue<std::uint32_t, std::vector<std::uint32_t>, std::greater<>> readyMinHeap;
    for (std::uint32_t ordinal = 0U; ordinal < static_cast<std::uint32_t>(nodeCount); ++ordinal) {
        if (remainingIncomingDegree[ordinal] == 0U) {
            readyMinHeap.push(ordinal);
        }
    }
    topologicalOrdinalsOut.clear();
    topologicalOrdinalsOut.reserve(nodeCount);
    while (!readyMinHeap.empty()) {
        const std::uint32_t currentOrdinal = readyMinHeap.top();
        readyMinHeap.pop();
        topologicalOrdinalsOut.push_back(currentOrdinal);
        for (const std::uint32_t successorOrdinal : adjacencyGraph.outgoingOrdinals[currentOrdinal]) {
            if (--remainingIncomingDegree[successorOrdinal] == 0U) {
                readyMinHeap.push(successorOrdinal);
            }
        }
    }
    return topologicalOrdinalsOut.size() == nodeCount;
}

void assignOverlappedExecutionWaves(const std::vector<const RenderGraphPassNode*>& sortedPasses,
                                    const DirectedAdjacencyGraph& adjacencyGraph,
                                    const std::vector<std::uint32_t>& topologicalOrdinals,
                                    std::vector<std::uint32_t>& assignedWaveIndicesOut) {
    const std::size_t passCount = sortedPasses.size();
    std::vector<std::uint32_t> earliestWave(passCount, 0U);
    std::uint32_t maximumEarliestWave = 0U;
    for (const std::uint32_t ordinal : topologicalOrdinals) {
        std::uint32_t earliest = 0U;
        for (const std::uint32_t predecessorOrdinal : adjacencyGraph.incomingOrdinals[ordinal]) {
            earliest = std::max(earliest, earliestWave[predecessorOrdinal] + 1U);
        }
        earliestWave[ordinal] = earliest;
        maximumEarliestWave = std::max(maximumEarliestWave, earliest);
    }

    std::vector<bool> waveHasGraphicsPass(static_cast<std::size_t>(maximumEarliestWave) + 1U, false);
    std::vector<std::uint32_t> latestWave(passCount, maximumEarliestWave);
    for (std::uint32_t ordinal = 0U; ordinal < static_cast<std::uint32_t>(passCount); ++ordinal) {
        if (sortedPasses[ordinal]->queueClass == RenderGraphQueueClass::Graphics) {
            waveHasGraphicsPass[earliestWave[ordinal]] = true;
            latestWave[ordinal] = earliestWave[ordinal];
        }
    }

    for (auto reverseIterator = topologicalOrdinals.rbegin(); reverseIterator != topologicalOrdinals.rend();
         ++reverseIterator) {
        const std::uint32_t ordinal = *reverseIterator;
        if (sortedPasses[ordinal]->queueClass == RenderGraphQueueClass::Graphics) {
            continue;
        }
        std::uint32_t latest = maximumEarliestWave;
        for (const std::uint32_t successorOrdinal : adjacencyGraph.outgoingOrdinals[ordinal]) {
            if (latestWave[successorOrdinal] > 0U) {
                latest = std::min(latest, latestWave[successorOrdinal] - 1U);
            } else {
                latest = 0U;
            }
        }
        latestWave[ordinal] = std::max(latest, earliestWave[ordinal]);
    }

    assignedWaveIndicesOut.assign(passCount, 0U);
    for (const std::uint32_t ordinal : topologicalOrdinals) {
        if (sortedPasses[ordinal]->queueClass == RenderGraphQueueClass::Graphics) {
            assignedWaveIndicesOut[ordinal] = earliestWave[ordinal];
            continue;
        }
        std::uint32_t minimumWave = 0U;
        for (const std::uint32_t predecessorOrdinal : adjacencyGraph.incomingOrdinals[ordinal]) {
            minimumWave = std::max(minimumWave, assignedWaveIndicesOut[predecessorOrdinal] + 1U);
        }
        const std::uint32_t maximumWave = std::max(minimumWave, latestWave[ordinal]);
        std::uint32_t selectedWave = minimumWave;
        for (std::uint32_t candidateWave = minimumWave;
             candidateWave <= maximumWave && candidateWave < waveHasGraphicsPass.size(); ++candidateWave) {
            if (waveHasGraphicsPass[candidateWave]) {
                selectedWave = candidateWave;
                break;
            }
        }
        assignedWaveIndicesOut[ordinal] = selectedWave;
    }
}

} // namespace

RenderGraphAsyncSchedule compileRenderGraphAsyncSchedule(const RenderGraphDefinition& definition) {
    RenderGraphAsyncSchedule schedule{};
    schedule.asyncComputeOverlapEnabled = definition.enableAsyncComputeOverlap;
    schedule.totalPassCount = static_cast<std::uint32_t>(definition.passes.size());

    const detail::DerivedRenderGraphDependencies derived = detail::deriveRenderGraphHazardEdges(definition);
    schedule.dependencyEdges = derived.dependencyEdges;
    if (!derived.passTableValid || derived.invalidReferenceCount > 0U || derived.selfCycleDetected) {
        schedule.hasCycle = derived.selfCycleDetected;
        schedule.unresolvedHazardCount = derived.invalidReferenceCount;
        schedule.valid = false;
        return schedule;
    }
    const std::size_t passCount = derived.sortedPasses.size();
    if (passCount == 0U) {
        schedule.valid = true;
        return schedule;
    }

    DirectedAdjacencyGraph adjacencyGraph(passCount);
    for (const RenderGraphDependencyEdge& edge : derived.dependencyEdges) {
        const std::uint32_t producerOrdinal = derived.passIndexToOrdinal.at(edge.producerPassIndex);
        const std::uint32_t consumerOrdinal = derived.passIndexToOrdinal.at(edge.consumerPassIndex);
        adjacencyGraph.addUniqueEdge(producerOrdinal, consumerOrdinal);
    }

    std::uint32_t previousGraphicsOrdinal = invalidRenderGraphPassIndex;
    for (std::uint32_t ordinal = 0U; ordinal < static_cast<std::uint32_t>(passCount); ++ordinal) {
        if (derived.sortedPasses[ordinal]->queueClass == RenderGraphQueueClass::Graphics) {
            ++schedule.graphicsPassCount;
            if (previousGraphicsOrdinal != invalidRenderGraphPassIndex) {
                adjacencyGraph.addUniqueEdge(previousGraphicsOrdinal, ordinal);
            }
            previousGraphicsOrdinal = ordinal;
        } else {
            ++schedule.asyncComputePassCount;
        }
    }

    std::vector<std::uint32_t> topologicalOrdinals;
    if (!computeTopologicalOrder(adjacencyGraph, topologicalOrdinals)) {
        schedule.hasCycle = true;
        schedule.valid = false;
        return schedule;
    }

    std::vector<std::uint32_t> assignedWaveIndices(passCount, 0U);
    if (definition.enableAsyncComputeOverlap) {
        assignOverlappedExecutionWaves(derived.sortedPasses, adjacencyGraph, topologicalOrdinals, assignedWaveIndices);
    } else {
        for (std::uint32_t ordinal = 0U; ordinal < static_cast<std::uint32_t>(passCount); ++ordinal) {
            assignedWaveIndices[ordinal] = ordinal;
        }
    }

    std::uint32_t maximumWaveIndex = 0U;
    for (const std::uint32_t waveIndex : assignedWaveIndices) {
        maximumWaveIndex = std::max(maximumWaveIndex, waveIndex);
    }
    schedule.executionWaveCount = maximumWaveIndex + 1U;
    schedule.executionWaves.resize(schedule.executionWaveCount);
    for (std::uint32_t waveIndex = 0U; waveIndex < schedule.executionWaveCount; ++waveIndex) {
        schedule.executionWaves[waveIndex].waveIndex = waveIndex;
    }

    for (std::uint32_t ordinal = 0U; ordinal < static_cast<std::uint32_t>(passCount); ++ordinal) {
        const RenderGraphPassNode& passNode = *derived.sortedPasses[ordinal];
        RenderGraphExecutionWave& wave = schedule.executionWaves[assignedWaveIndices[ordinal]];
        if (passNode.queueClass == RenderGraphQueueClass::Graphics) {
            wave.graphicsPassIndices.push_back(passNode.passIndex);
        } else {
            wave.asyncComputePassIndices.push_back(passNode.passIndex);
        }
    }

    std::uint32_t nextComputeBatchIndex = 0U;
    std::vector<std::uint32_t> waveSharedComputeBatchIndex(schedule.executionWaveCount, invalidRenderGraphPassIndex);
    for (RenderGraphExecutionWave& wave : schedule.executionWaves) {
        wave.hasAsyncGraphicsOverlap = !wave.graphicsPassIndices.empty() && !wave.asyncComputePassIndices.empty();
        if (wave.hasAsyncGraphicsOverlap) {
            ++schedule.overlappedWaveCount;
        }
        if (wave.asyncComputePassIndices.empty()) {
            continue;
        }
        std::uint32_t mergeableCountInWave = 0U;
        for (const std::uint32_t computePassIndex : wave.asyncComputePassIndices) {
            const std::uint32_t ordinal = derived.passIndexToOrdinal.at(computePassIndex);
            if (derived.sortedPasses[ordinal]->allowComputeEncoderBatchMerge) {
                ++mergeableCountInWave;
            }
        }
        if (definition.enableAsyncComputeOverlap && mergeableCountInWave > 0U) {
            waveSharedComputeBatchIndex[wave.waveIndex] = nextComputeBatchIndex++;
            if (mergeableCountInWave > 1U) {
                schedule.eliminatedComputeBarrierCount += (mergeableCountInWave - 1U);
            }
        }
    }

    bool anyAuxiliaryAsyncCommandBufferPass = false;
    schedule.scheduledPasses.reserve(passCount);
    for (std::uint32_t ordinal = 0U; ordinal < static_cast<std::uint32_t>(passCount); ++ordinal) {
        const RenderGraphPassNode& passNode = *derived.sortedPasses[ordinal];
        const std::uint32_t waveIndex = assignedWaveIndices[ordinal];
        const RenderGraphExecutionWave& wave = schedule.executionWaves[waveIndex];
        const bool overlapsGraphics =
            passNode.queueClass == RenderGraphQueueClass::AsyncCompute && !wave.graphicsPassIndices.empty();
        const bool auxiliaryBufferCandidate =
            definition.enableAsyncComputeOverlap && definition.enableAuxiliaryAsyncCommandBuffer &&
            passNode.queueClass == RenderGraphQueueClass::AsyncCompute &&
            passNode.eligibleForAuxiliaryAsyncCommandBuffer && adjacencyGraph.incomingOrdinals[ordinal].empty();
        if (overlapsGraphics) {
            ++schedule.asyncComputeOverlappedPassCount;
        }
        if (auxiliaryBufferCandidate) {
            anyAuxiliaryAsyncCommandBufferPass = true;
        }
        std::uint32_t computeBatchIndex = invalidRenderGraphPassIndex;
        if (passNode.queueClass == RenderGraphQueueClass::AsyncCompute) {
            if (definition.enableAsyncComputeOverlap && passNode.allowComputeEncoderBatchMerge &&
                waveSharedComputeBatchIndex[waveIndex] != invalidRenderGraphPassIndex) {
                computeBatchIndex = waveSharedComputeBatchIndex[waveIndex];
            } else {
                computeBatchIndex = nextComputeBatchIndex++;
            }
        }
        schedule.scheduledPasses.push_back(RenderGraphScheduledPass{
            .passIndex = passNode.passIndex,
            .passName = passNode.passName,
            .queueClass = passNode.queueClass,
            .executionWaveIndex = waveIndex,
            .computeBatchIndex = computeBatchIndex,
            .overlappedGraphicsPassIndex =
                overlapsGraphics ? wave.graphicsPassIndices.front() : invalidRenderGraphPassIndex,
            .overlapsWithGraphicsQueue = overlapsGraphics,
            .scheduledInAuxiliaryCommandBuffer = auxiliaryBufferCandidate,
        });
    }

    schedule.baselineComputeBarrierCount = schedule.asyncComputePassCount;
    schedule.compiledComputeBarrierCount =
        schedule.baselineComputeBarrierCount >= schedule.eliminatedComputeBarrierCount
            ? (schedule.baselineComputeBarrierCount - schedule.eliminatedComputeBarrierCount)
            : 0U;
    schedule.asyncComputeCommandBufferCount = anyAuxiliaryAsyncCommandBufferPass ? 1U : 0U;

    std::flat_map<std::uint64_t, RenderGraphSyncPoint> syncPointsByKey;
    for (const RenderGraphDependencyEdge& edge : derived.dependencyEdges) {
        if (!edge.crossesQueueBoundary) {
            continue;
        }
        const std::uint32_t producerOrdinal = derived.passIndexToOrdinal.at(edge.producerPassIndex);
        const std::uint32_t consumerOrdinal = derived.passIndexToOrdinal.at(edge.consumerPassIndex);
        const std::uint32_t sourceWave = assignedWaveIndices[producerOrdinal];
        const std::uint32_t destinationWave = assignedWaveIndices[consumerOrdinal];
        const RenderGraphQueueClass signalQueue = derived.sortedPasses[producerOrdinal]->queueClass;
        const RenderGraphQueueClass waitQueue = derived.sortedPasses[consumerOrdinal]->queueClass;
        const std::uint64_t syncKey =
            (static_cast<std::uint64_t>(sourceWave) << 34U) | (static_cast<std::uint64_t>(destinationWave) << 2U) |
            (static_cast<std::uint64_t>(signalQueue) << 1U) | static_cast<std::uint64_t>(waitQueue);
        RenderGraphSyncPoint& syncPoint = syncPointsByKey[syncKey];
        if (syncPoint.dependencyEdgeCount == 0U) {
            syncPoint = RenderGraphSyncPoint{
                .sourceWaveIndex = sourceWave,
                .destinationWaveIndex = destinationWave,
                .signalQueue = signalQueue,
                .waitQueue = waitQueue,
                .dependencyEdgeCount = 1U,
            };
        } else {
            ++syncPoint.dependencyEdgeCount;
        }
    }
    schedule.crossQueueSyncPoints.reserve(syncPointsByKey.size());
    for (const auto& [syncKey, syncPoint] : syncPointsByKey) {
        static_cast<void>(syncKey);
        schedule.crossQueueSyncPoints.push_back(syncPoint);
    }
    schedule.crossQueueSyncPointCount = static_cast<std::uint32_t>(schedule.crossQueueSyncPoints.size());

    static_cast<void>(validateRenderGraphAsyncSchedule(definition, schedule));
    return schedule;
}

} // namespace derivean::render::renderGraph
