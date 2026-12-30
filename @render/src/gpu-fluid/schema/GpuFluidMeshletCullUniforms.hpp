#pragma once

#include "gpu-fluid/constant/GpuFluidConstants.hpp"

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::gpuFluid {

// Matches Slang GpuFluidMeshletCullUniforms (304 bytes = 19 x 16B std140).
struct alignas(16) GpuFluidMeshletCullUniforms {
    glm::mat4 cullViewProjection{1.0f};
    glm::mat4 hiZViewProjection{1.0f};
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::vec4 eyeProjectedMetersAndRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    glm::uvec4 hiZDimensionsAndTargetKind{1U, 1U, 1U, gpuFluidKindTranslucent};
    glm::uvec4 bufferOffsetsAndCounts{gpuFluidMeshletTotalCount, 0U, 0U, 0U};
    glm::vec4 hiZViewportOriginAndScaleNormalized{0.0f, 0.0f, 1.0f, 1.0f};
    glm::vec4 hiZNearFarAndOptions{0.1f, 100000.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GpuFluidMeshletCullUniforms) == 304U && alignof(GpuFluidMeshletCullUniforms) == 16U);

} // namespace derivean::render::gpuFluid
