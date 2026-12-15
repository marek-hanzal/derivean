#pragma once

#include "surface-chunk-stream/schema/SurfaceChunk.hpp"

#include <glm/vec2.hpp>
#include <vector>

namespace derivean::engine::surfaceExplorer {

struct SurfaceChunkStream {
    glm::ivec2 centerMeters{};
    int altitudeFloorMeters = 0;
    std::vector<SurfaceChunk> chunks;
};

} // namespace derivean::engine::surfaceExplorer
