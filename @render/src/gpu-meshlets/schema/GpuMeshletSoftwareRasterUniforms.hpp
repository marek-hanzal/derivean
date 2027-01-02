#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuMeshletSoftwareRasterUniforms (32 bytes, 2 x uint4 std140).
struct alignas(16) GpuMeshletSoftwareRasterUniforms {
    // x = softwareListBaseOffset, y = softwareCountWordOffset, z = maximumMeshletCount, w = rasterPassPhase (0 or 1).
    glm::uvec4 dispatchAndPassOptions{0U, 0U, 0U, 0U};
    // x = clearRowGroupCountX, y = clearViewportHeightPixels, z = reserved0, w = reserved1.
    glm::uvec4 clearGridAndReserved{1U, 1U, 0U, 0U};
};

static_assert(sizeof(GpuMeshletSoftwareRasterUniforms) == 32U && alignof(GpuMeshletSoftwareRasterUniforms) == 16U);

} // namespace derivean::render::gpuMeshlets
