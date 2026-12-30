#pragma once

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletCullUniforms (336 bytes, 21 x 16B std140).
struct alignas(16) GpuTerrainMeshletCullUniforms {
    glm::mat4 cullViewProjection{1.0f};
    glm::mat4 hiZViewProjection{1.0f};
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::vec4 eyeProjectedMetersAndRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    // xyz = currentEyeProjectedMeters - hiZEyeProjectedMeters, w = bandACutoutRadiusMeters.
    glm::vec4 hiZEyeDeltaAndBandACutout{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = observerChartMeters, w = isShadowPass (> 0.5).
    glm::vec4 observerChartAndShadowFlag{0.0f, 0.0f, 0.0f, 0.0f};
    // x = hiZWidth, y = hiZHeight, z = hiZMipCount, w = cullPassMode (0..3).
    glm::uvec4 hiZDimensionsAndMode{1U, 1U, 1U, 0U};
    // x = totalMeshletCount, y = visibleListBaseOffset, z = indirectCommandSlot, w = indicesPerMeshlet.
    glm::uvec4 bufferOffsetsAndCounts{gpuTerrainMeshletTotalCount, 0U, 0U, gpuTerrainMeshletTotalIndexCount};
    // xy = normalizedViewportOrigin, zw = normalizedViewportScale.
    glm::vec4 hiZViewportOriginAndScaleNormalized{0.0f, 0.0f, 1.0f, 1.0f};
    // x = nearPlaneMeters, y = farPlaneMeters, z = enableBackfaceConeCull (> 0.5), w = reserved.
    glm::vec4 hiZNearFarAndOptions{0.06f, 1'000'000.0f, 1.0f, 0.0f};
};

static_assert(sizeof(GpuTerrainMeshletCullUniforms) == 336U && alignof(GpuTerrainMeshletCullUniforms) == 16U);

} // namespace derivean::render::gpuMeshlets
