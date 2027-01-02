#pragma once

#include "render-graph/fn/DeriveRenderGraphHazardEdges.hpp"
#include "render-graph/schema/RenderGraphAsyncSchedule.hpp"
#include "render-graph/schema/RenderGraphDefinition.hpp"

#include <cstdint>
#include <flat_map>
#include <flat_set>

namespace derivean::render::renderGraph {

// Exhaustive deterministic verifier for a compiled FrameGraph async-compute overlap schedule:
// re-derives every RAW, WAR, WAW, and explicit pass dependency directly from RenderGraphDefinition and proves:
//   1. Zero dependency cycles and valid pass table mapping.
//   2. Strictly wave(producer) < wave(consumer) across every resource and explicit hazard edge.
//   3. At most one Graphics pass per execution wave (preserving FIFO Graphics queue order).
//   4. Every Graphics-overlapped AsyncCompute pass shares an execution wave with a hazard-independent Graphics pass.
[[nodiscard]] inline bool validateRenderGraphAsyncSchedule(const RenderGraphDefinition& definition,
                                                           RenderGraphAsyncSchedule& scheduleInOut) {
    const detail::DerivedRenderGraphDependencies derived = detail::deriveRenderGraphHazardEdges(definition);
    std::uint32_t unresolvedHazardCount = derived.invalidReferenceCount;
    bool allInvariantsValid = derived.passTableValid && !derived.selfCycleDetected && !scheduleInOut.hasCycle;

    if (scheduleInOut.scheduledPasses.size() != definition.passes.size()) {
        allInvariantsValid = false;
    }

    std::flat_map<std::uint32_t, const RenderGraphScheduledPass*> scheduledByPassIndex;
    std::flat_set<std::uint32_t> occupiedGraphicsWaves;
    std::uint32_t previousGraphicsWave = invalidRenderGraphPassIndex;

    for (const RenderGraphScheduledPass& scheduledPass : scheduleInOut.scheduledPasses) {
        if (scheduledPass.passIndex == invalidRenderGraphPassIndex ||
            scheduledPass.executionWaveIndex == invalidRenderGraphPassIndex) {
            allInvariantsValid = false;
            continue;
        }
        const auto [iterator, inserted] = scheduledByPassIndex.emplace(scheduledPass.passIndex, &scheduledPass);
        static_cast<void>(iterator);
        if (!inserted) {
            allInvariantsValid = false;
            continue;
        }
        if (scheduledPass.queueClass == RenderGraphQueueClass::Graphics) {
            if (!occupiedGraphicsWaves.emplace(scheduledPass.executionWaveIndex).second) {
                ++unresolvedHazardCount;
            }
        }
    }

    for (const RenderGraphPassNode* passPointer : derived.sortedPasses) {
        const auto scheduledIterator = scheduledByPassIndex.find(passPointer->passIndex);
        if (scheduledIterator == scheduledByPassIndex.end()) {
            allInvariantsValid = false;
            continue;
        }
        const RenderGraphScheduledPass& scheduledPass = *scheduledIterator->second;
        if (scheduledPass.queueClass != passPointer->queueClass) {
            allInvariantsValid = false;
        }
        if (passPointer->queueClass == RenderGraphQueueClass::Graphics) {
            if (previousGraphicsWave != invalidRenderGraphPassIndex &&
                scheduledPass.executionWaveIndex <= previousGraphicsWave) {
                ++unresolvedHazardCount;
            }
            previousGraphicsWave = scheduledPass.executionWaveIndex;
        }
    }

    std::flat_set<std::uint64_t> directDependencyPairs;
    for (const RenderGraphDependencyEdge& edge : derived.dependencyEdges) {
        const auto producerIterator = scheduledByPassIndex.find(edge.producerPassIndex);
        const auto consumerIterator = scheduledByPassIndex.find(edge.consumerPassIndex);
        if (producerIterator == scheduledByPassIndex.end() || consumerIterator == scheduledByPassIndex.end()) {
            ++unresolvedHazardCount;
            continue;
        }
        const std::uint32_t producerWave = producerIterator->second->executionWaveIndex;
        const std::uint32_t consumerWave = consumerIterator->second->executionWaveIndex;
        if (producerWave >= consumerWave) {
            ++unresolvedHazardCount;
        }
        directDependencyPairs.emplace((static_cast<std::uint64_t>(edge.producerPassIndex) << 32U) |
                                      static_cast<std::uint64_t>(edge.consumerPassIndex));
    }

    for (const RenderGraphScheduledPass& scheduledPass : scheduleInOut.scheduledPasses) {
        if (!scheduledPass.overlapsWithGraphicsQueue) {
            continue;
        }
        if (scheduledPass.queueClass != RenderGraphQueueClass::AsyncCompute ||
            scheduledPass.overlappedGraphicsPassIndex == invalidRenderGraphPassIndex) {
            allInvariantsValid = false;
            continue;
        }
        const auto graphicsIterator = scheduledByPassIndex.find(scheduledPass.overlappedGraphicsPassIndex);
        if (graphicsIterator == scheduledByPassIndex.end() ||
            graphicsIterator->second->queueClass != RenderGraphQueueClass::Graphics ||
            graphicsIterator->second->executionWaveIndex != scheduledPass.executionWaveIndex) {
            ++unresolvedHazardCount;
            continue;
        }
        const std::uint64_t forwardPair = (static_cast<std::uint64_t>(scheduledPass.passIndex) << 32U) |
                                          static_cast<std::uint64_t>(scheduledPass.overlappedGraphicsPassIndex);
        const std::uint64_t reversePair =
            (static_cast<std::uint64_t>(scheduledPass.overlappedGraphicsPassIndex) << 32U) |
            static_cast<std::uint64_t>(scheduledPass.passIndex);
        if (directDependencyPairs.contains(forwardPair) || directDependencyPairs.contains(reversePair)) {
            ++unresolvedHazardCount;
        }
    }

    scheduleInOut.unresolvedHazardCount = unresolvedHazardCount;
    scheduleInOut.valid = allInvariantsValid && (unresolvedHazardCount == 0U);
    return scheduleInOut.valid;
}

} // namespace derivean::render::renderGraph
