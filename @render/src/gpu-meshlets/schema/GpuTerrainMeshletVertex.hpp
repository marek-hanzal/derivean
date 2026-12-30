#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletVertex (32 bytes, 2 x 16B std140).
struct alignas(16) GpuTerrainMeshletVertex {
    // x = chartEastMeters, y = elevationMeters, z = chartSouthMeters, w = skirtDropMeters (0 on surface).
    glm::vec4 chartPositionAndSkirt{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = chartUnitNormal, w = slopeGradient.
    glm::vec4 chartNormalAndSlope{0.0f, 1.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuTerrainMeshletVertex) == 32U && alignof(GpuTerrainMeshletVertex) == 16U);

} // namespace derivean::render::gpuMeshlets
