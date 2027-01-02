#pragma once

#include <cstdint>

namespace derivean::render::renderGraph {

// Distinguishes 2D GPU textures from linear storage/indirect GPU buffers managed by the render-graph pool.
enum class TransientResourceKind : std::uint8_t {
    Texture2D = 0U,
    Buffer = 1U,
};

} // namespace derivean::render::renderGraph
