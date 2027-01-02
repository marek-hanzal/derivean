#pragma once

#include "render-graph/schema/RenderGraphQueueClass.hpp"

#include <cstdint>
#include <string_view>
#include <vector>

namespace derivean::render::renderGraph {

// One ordered render or compute pass node declaring its queue class, logical transient resource accesses, persistent
// external resource accesses for exact RAW/WAR/WAW hazard tracking, and optional explicit pass dependencies.
struct RenderGraphPassNode {
    std::uint32_t passIndex = 0U;
    std::string_view passName{};
    std::vector<std::uint32_t> readTextureIdentifiers{};
    std::vector<std::uint32_t> writeTextureIdentifiers{};
    std::vector<std::uint32_t> readBufferIdentifiers{};
    std::vector<std::uint32_t> writeBufferIdentifiers{};
    RenderGraphQueueClass queueClass = RenderGraphQueueClass::Graphics;
    std::vector<std::uint32_t> readExternalResourceIdentifiers{};
    std::vector<std::uint32_t> writeExternalResourceIdentifiers{};
    std::vector<std::uint32_t> explicitDependencyPassIndices{};
    bool allowComputeEncoderBatchMerge = true;
    bool eligibleForAuxiliaryAsyncCommandBuffer = false;
};

} // namespace derivean::render::renderGraph
