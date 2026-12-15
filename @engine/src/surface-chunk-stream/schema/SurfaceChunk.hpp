#pragma once

#include <cstdint>

namespace derivean::engine::surfaceExplorer {

struct SurfaceChunk {
    int westMeters = 0;
    int northMeters = 0;
    int edgeMeters = 0;
    std::uint8_t coarseEdges = 0U;
    std::uint8_t fineEdges = 0U;
};

} // namespace derivean::engine::surfaceExplorer
