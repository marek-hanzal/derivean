#pragma once

#include "render-graph/constant/RenderGraphConstants.hpp"
#include "render-graph/schema/RenderGraphHazardKind.hpp"
#include "render-graph/schema/RenderGraphQueueClass.hpp"

#include <cstdint>
#include <string_view>
#include <vector>

namespace derivean::render::renderGraph {

// Directed hazard dependency edge derived from resource accesses or explicit ordering declarations.
struct RenderGraphDependencyEdge {
    std::uint32_t producerPassIndex = invalidRenderGraphPassIndex;
    std::uint32_t consumerPassIndex = invalidRenderGraphPassIndex;
    RenderGraphHazardKind hazardKind = RenderGraphHazardKind::ReadAfterWrite;
    bool crossesQueueBoundary = false;
};

// Compiled wave, batch, and concurrency overlap assignment for one render-graph pass node.
struct RenderGraphScheduledPass {
    std::uint32_t passIndex = invalidRenderGraphPassIndex;
    std::string_view passName{};
    RenderGraphQueueClass queueClass = RenderGraphQueueClass::Graphics;
    std::uint32_t executionWaveIndex = invalidRenderGraphPassIndex;
    std::uint32_t computeBatchIndex = invalidRenderGraphPassIndex;
    std::uint32_t overlappedGraphicsPassIndex = invalidRenderGraphPassIndex;
    bool overlapsWithGraphicsQueue = false;
    bool scheduledInAuxiliaryCommandBuffer = false;
};

// One logical execution wave grouping passes that can execute concurrently without data hazards.
struct RenderGraphExecutionWave {
    std::uint32_t waveIndex = 0U;
    std::vector<std::uint32_t> graphicsPassIndices{};
    std::vector<std::uint32_t> asyncComputePassIndices{};
    bool hasAsyncGraphicsOverlap = false;
};

// Coalesced cross-queue synchronization point between a producer wave on one queue and a consumer wave on the other.
struct RenderGraphSyncPoint {
    std::uint32_t sourceWaveIndex = 0U;
    std::uint32_t destinationWaveIndex = 0U;
    RenderGraphQueueClass signalQueue = RenderGraphQueueClass::Graphics;
    RenderGraphQueueClass waitQueue = RenderGraphQueueClass::AsyncCompute;
    std::uint32_t dependencyEdgeCount = 0U;
};

// Deterministic output of the FrameGraph async-compute dependency and overlap scheduler (O'Donnell GDC 2017;
// Khronos Vulkan 1.3 Synchronization2; Apple Metal Best Practices — Concurrent Compute & Render Encoding;
// docs/credits.md).
struct RenderGraphAsyncSchedule {
    bool valid = false;
    bool asyncComputeOverlapEnabled = false;
    bool hasCycle = false;
    std::uint32_t unresolvedHazardCount = 0U;
    std::uint32_t totalPassCount = 0U;
    std::uint32_t graphicsPassCount = 0U;
    std::uint32_t asyncComputePassCount = 0U;
    std::uint32_t executionWaveCount = 0U;
    std::uint32_t overlappedWaveCount = 0U;
    std::uint32_t asyncComputeOverlappedPassCount = 0U;
    std::uint32_t crossQueueSyncPointCount = 0U;
    std::uint32_t baselineComputeBarrierCount = 0U;
    std::uint32_t compiledComputeBarrierCount = 0U;
    std::uint32_t eliminatedComputeBarrierCount = 0U;
    std::uint32_t asyncComputeCommandBufferCount = 0U;
    std::vector<RenderGraphDependencyEdge> dependencyEdges{};
    std::vector<RenderGraphScheduledPass> scheduledPasses{};
    std::vector<RenderGraphExecutionWave> executionWaves{};
    std::vector<RenderGraphSyncPoint> crossQueueSyncPoints{};
};

} // namespace derivean::render::renderGraph
