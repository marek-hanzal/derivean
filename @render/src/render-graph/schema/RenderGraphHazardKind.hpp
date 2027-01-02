#pragma once

#include <cstdint>

namespace derivean::render::renderGraph {

// Data-dependency hazard class between two passes in a compiled FrameGraph DAG.
enum class RenderGraphHazardKind : std::uint8_t {
    ReadAfterWrite = 0U,
    WriteAfterRead = 1U,
    WriteAfterWrite = 2U,
    ExplicitDependency = 3U,
};

} // namespace derivean::render::renderGraph
