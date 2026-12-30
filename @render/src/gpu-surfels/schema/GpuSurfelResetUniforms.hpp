#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuSurfels {

// Matches Slang GpuSurfelResetUniforms (16 bytes, std140).
struct alignas(16) GpuSurfelResetUniforms {
    glm::uvec4 resetCounts{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GpuSurfelResetUniforms) == 16U && alignof(GpuSurfelResetUniforms) == 16U);

} // namespace derivean::render::gpuSurfels
