#pragma once

#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::gpuMeshlets {

// Matches Slang GpuTerrainMeshletCullUniforms (352 bytes, 22 x 16B std140).
struct alignas(16) GpuTerrainMeshletCullUniforms {
    glm::mat4 cullViewProjection{1.0f};
    glm::mat4 hiZViewProjection{1.0f};
    std::array<glm::vec4, 6U> frustumPlanes{};
    glm::vec4 eyeProjectedMetersAndRadius{0.0f, 0.0f, 0.0f, 6'371'000.0f};
    // xyz = currentEyeProjectedMeters - hiZEyeProjectedMeters, w = bandACutoutRadiusMeters.
    glm::vec4 hiZEyeDeltaAndBandACutout{0.0f, 0.0f, 0.0f, 0.0f};
    // xyz = observerChartMeters, w = softwareRasterMaximumMeshletExtentPixels.
    glm::vec4 observerChartAndReserved{0.0f, 0.0f, 0.0f, 0.0f};
    // x = hiZWidth, y = hiZHeight, z = hiZMipCount, w = cullPassMode (0..2).
    glm::uvec4 hiZDimensionsAndMode{1U, 1U, 1U, 0U};
    // x = totalMeshletCount, y = visibleListBaseOffset, z = indirectCommandSlot, w = indicesPerMeshlet.
    glm::uvec4 bufferOffsetsAndCounts{gpuTerrainMeshletTotalCount, 0U, 0U, gpuTerrainMeshletTotalIndexCount};
    // xy = normalizedViewportOrigin, zw = normalizedViewportScale.
    glm::vec4 hiZViewportOriginAndScaleNormalized{0.0f, 0.0f, 1.0f, 1.0f};
    // x = nearPlaneMeters, y = farPlaneMeters, z = enableBackfaceConeCull (> 0.5), w =
    // softwareRasterMaximumTriangleSpanPixels.
    glm::vec4 hiZNearFarAndOptions{0.06f, 1'000'000.0f, 1.0f, 0.0f};
    // x = activeViewportOriginX, y = activeViewportOriginY, z = activeViewportWidthPixels, w =
    // activeViewportHeightPixels.
    glm::uvec4 renderViewportOriginAndExtentPixels{0U, 0U, 1U, 1U};
};

static_assert(sizeof(GpuTerrainMeshletCullUniforms) == 352U && alignof(GpuTerrainMeshletCullUniforms) == 16U);

} // namespace derivean::render::gpuMeshlets
