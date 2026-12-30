#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuSurfels {

// Matches Slang GpuSurfelBrickSummary (16 bytes, std140).
struct alignas(16) GpuSurfelBrickSummary {
    glm::uvec4 surfelCountAndElevationBounds{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GpuSurfelBrickSummary) == 16U && alignof(GpuSurfelBrickSummary) == 16U);

} // namespace derivean::render::gpuSurfels
