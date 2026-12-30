#pragma once

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::gpuSurfels {

// Matches Slang GpuSurfelFrameUniforms (272 bytes, 17 x 16B std140, zero bare float3).
struct alignas(16) GpuSurfelFrameUniforms {
    glm::mat4 viewProjection{1.0f};
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::vec4 eyeProjectedMetersAndRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    glm::vec4 observerChartAndElapsedSeconds{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 hiZViewportOriginAndScaleNormalized{0.0f, 0.0f, 1.0f, 1.0f};
    glm::vec4 nearFarAndWindParameters{0.15f, 100'000.0f, 135.0f, 5.5f};
    glm::uvec4 viewportDimensionsAndTileGrid{0U, 0U, 0U, 0U};
    glm::uvec4 targetAndHiZDimensions{1U, 1U, 1U, 1U};
    glm::uvec4 countsAndHiZMipCount{0U, 0U, 1U, 1U};
};

static_assert(sizeof(GpuSurfelFrameUniforms) == 272U && alignof(GpuSurfelFrameUniforms) == 16U);

} // namespace derivean::render::gpuSurfels
