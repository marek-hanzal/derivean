#pragma once

#include <cstdint>

namespace derivean::render::renderGraph {

// Logical GPU queue classification for FrameGraph passes:
//   Graphics: rasterization and presentation passes serialized in FIFO program order on the Graphics queue.
//   AsyncCompute: compute passes eligible to overlap concurrently with Graphics passes and independent AsyncCompute
//                 passes whenever resource hazard dependencies (RAW/WAR/WAW) permit.
enum class RenderGraphQueueClass : std::uint8_t {
    Graphics = 0U,
    AsyncCompute = 1U,
};

} // namespace derivean::render::renderGraph
