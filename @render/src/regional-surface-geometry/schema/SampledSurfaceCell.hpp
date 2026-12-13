#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <array>

namespace derivean::render::world {

struct SampledSurfaceCell {
    engine::surfaceExplorer::SurfaceVoxelColumn column{};
    float surfaceTemperatureKelvin = 0.0f;
};

using SampledChunkCells = std::array<SampledSurfaceCell, engine::surfaceExplorer::cellsPerSurfaceChunkSide *
                                                             engine::surfaceExplorer::cellsPerSurfaceChunkSide>;

} // namespace derivean::render::world
