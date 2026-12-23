#pragma once

#include "surface-chunk-cache/schema/TranslucentWaterSample.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
#include <cstddef>

namespace derivean::render::world {

// Per-cell and owned same-LOD border translucent water samples captured during finest-LOD chunk baking
// for 3D translucent water voxel roof and vertical wave-step wall synthesis.
struct VoxelWaterChunkSamples {
    static constexpr std::size_t interiorCellCount =
        engine::surfaceExplorer::cellsPerSurfaceChunkSide * engine::surfaceExplorer::cellsPerSurfaceChunkSide;

    std::array<TranslucentWaterSample, interiorCellCount> interiorCells{};
    std::array<std::array<TranslucentWaterSample, engine::surfaceExplorer::cellsPerSurfaceChunkSide>, 4U>
        borderNeighbors{};
    bool anyWaterSample = false;
};

} // namespace derivean::render::world
