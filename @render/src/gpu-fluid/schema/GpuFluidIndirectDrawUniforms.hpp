#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang GpuFluidIndirectDrawUniforms (16 bytes, std140).
struct alignas(16) GpuFluidIndirectDrawUniforms {
    glm::uvec4 visibleBaseOffsetAndReserved{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GpuFluidIndirectDrawUniforms) == 16U && alignof(GpuFluidIndirectDrawUniforms) == 16U);

} // namespace derivean::render::gpuFluid
