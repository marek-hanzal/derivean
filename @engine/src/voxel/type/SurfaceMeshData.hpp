#pragma once

#include "voxel/type/SurfaceVertex.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::voxel {

struct SurfaceMeshData {
    std::vector<SurfaceVertex> vertices;
    std::vector<std::uint32_t> indices;
    std::uint32_t activeVertexCount = 0;
    std::uint32_t activeIndexCount = 0;
    std::uint32_t emittedQuadCount = 0;
};

} // namespace derivean::engine::voxel
