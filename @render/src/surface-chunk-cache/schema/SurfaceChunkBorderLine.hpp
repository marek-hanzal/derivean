#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>

namespace derivean::render::world {

struct SurfaceChunkBorderLine {
    bool owned = false;
    bool coarseNeighbor = false;
    std::array<SampledSurfaceCell, engine::surfaceExplorer::cellsPerSurfaceChunkSide> neighborCells{};
};

} // namespace derivean::render::world
