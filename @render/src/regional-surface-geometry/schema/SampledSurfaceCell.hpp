#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/schema/SurfaceVoxelColumn.hpp"

#include <array>
#include <glm/vec3.hpp>

namespace derivean::render::world {

struct SampledSurfaceCell {
    engine::surfaceExplorer::SurfaceVoxelColumn column{};
    float surfaceTemperatureKelvin = 0.0f;
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    float packedMatteAlbedo = 0.0f;
};

using SampledChunkCells = std::array<SampledSurfaceCell, engine::surfaceExplorer::cellsPerSurfaceChunkSide *
                                                             engine::surfaceExplorer::cellsPerSurfaceChunkSide>;

} // namespace derivean::render::world
