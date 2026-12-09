#pragma once

#include "surface-chunk-stream/schema/SurfaceChunk.hpp"

#include <glm/vec2.hpp>
#include <vector>

namespace derivean::engine::surfaceExplorer {

struct SurfaceChunkStream {
    glm::ivec2 centerMeters{};
    std::vector<SurfaceChunk> chunks;
};

} // namespace derivean::engine::surfaceExplorer
