#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::gpuSurfels {

// Matches Slang GpuSurfelBrickMetadata (32 bytes, 2 x 16B std140, zero bare float3).
struct alignas(16) GpuSurfelBrickMetadata {
    glm::vec4 brickOriginChartAndEdgeMeters{0.0f, 0.0f, 0.0f, 1.0f};
    glm::uvec4 slotAndRingMetadata{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GpuSurfelBrickMetadata) == 32U && alignof(GpuSurfelBrickMetadata) == 16U);

} // namespace derivean::render::gpuSurfels
