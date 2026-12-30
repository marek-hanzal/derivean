#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletDrawUniforms (32 bytes, 2 x 16B std140).
struct alignas(16) GpuTerrainMeshletDrawUniforms {
    // x = visibleListBaseOffset, y = reserved, z = reserved, w = reserved.
    glm::uvec4 drawOffsetsAndFlags{0U, 0U, 0U, 0U};
    // xyz = observerChartMeters, w = bandACutoutRadiusMeters.
    glm::vec4 observerChartAndBandACutout{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuTerrainMeshletDrawUniforms) == 32U && alignof(GpuTerrainMeshletDrawUniforms) == 16U);

} // namespace derivean::render::gpuMeshlets
