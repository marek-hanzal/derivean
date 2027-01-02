#pragma once

#include "render-graph/schema/RenderGraphPassNode.hpp"
#include "render-graph/schema/TransientBufferDescriptor.hpp"
#include "render-graph/schema/TransientTextureDescriptor.hpp"

#include <vector>

namespace derivean::render::renderGraph {

// Complete declarative input to the FrameGraph transient lifetime aliasing compiler.
struct RenderGraphDefinition {
    std::vector<TransientTextureDescriptor> textures{};
    std::vector<TransientBufferDescriptor> buffers{};
    std::vector<RenderGraphPassNode> passes{};
    bool enableAliasing = true;
};

} // namespace derivean::render::renderGraph
