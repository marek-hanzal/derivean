#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

struct SurfaceChunk {
    int westMeters;
    int northMeters;
    int edgeMeters;
    std::uint8_t coarseEdges = 0U;
};

} // namespace derivean::engine::surfaceExplorer
