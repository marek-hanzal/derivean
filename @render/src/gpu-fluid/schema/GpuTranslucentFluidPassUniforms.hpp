#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang ArchetypeTranslucentFluidPassUniforms (64 bytes, std140).
struct alignas(16) GpuTranslucentFluidPassUniforms {
    glm::vec4 viewportOriginAndInverseDepthSize{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 projectionNearFarAndOutputFlags{0.1f, 100000.0f, 0.0f, 0.0f};
    glm::vec4 cameraLookChartAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    glm::uvec4 viewportSizeAndOffsets{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GpuTranslucentFluidPassUniforms) == 64U && alignof(GpuTranslucentFluidPassUniforms) == 16U);

} // namespace derivean::render::gpuFluid
