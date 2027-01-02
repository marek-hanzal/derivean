#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang ArchetypeTranslucentFluidPassUniforms (80 bytes, std140).
struct alignas(16) GpuTranslucentFluidPassUniforms {
    glm::vec4 viewportOriginAndInverseDepthSize{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 projectionNearFarAndOutputFlags{0.1f, 100000.0f, 0.0f, 0.0f};
    glm::vec4 cameraLookChartAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    glm::uvec4 viewportSizeAndOffsets{0U, 0U, 0U, 0U};
    // x: nearPlaneMeters, y: farPlaneMeters, z: log2(far / near), w: active ? (1 / log2(far / near)) : 0.
    glm::vec4 volumetricFogDepthDistribution{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuTranslucentFluidPassUniforms) == 80U && alignof(GpuTranslucentFluidPassUniforms) == 16U);

} // namespace derivean::render::gpuFluid
