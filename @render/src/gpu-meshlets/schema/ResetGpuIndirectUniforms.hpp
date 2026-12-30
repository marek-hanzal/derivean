#pragma once

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang ResetGpuIndirectUniforms (16 bytes, std140).
struct alignas(16) ResetGpuIndirectUniforms {
    // x = commandSlotCount, y = indicesPerMeshlet, z = resetOccludedCounter (0 or 1), w = reserved.
    glm::uvec4 countsAndIndices{gpuTerrainIndirectSlotCount, gpuTerrainMeshletTotalIndexCount, 1U, 0U};
};

static_assert(sizeof(ResetGpuIndirectUniforms) == 16U && alignof(ResetGpuIndirectUniforms) == 16U);

} // namespace derivean::render::gpuMeshlets
