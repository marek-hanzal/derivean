#pragma once

#include <cstdint>
#include <glm/vec4.hpp>

namespace derivean::render::archetypeFluid {

// Vertex uniform slot 1 for ArchetypeOpaqueFluid.vert.slang (16 bytes).
struct alignas(16) ArchetypeFluidBatchUniforms {
    std::uint32_t baseVertexOffset = 0U;
    std::uint32_t reservedZero = 0U;
    std::uint32_t reservedOne = 0U;
    std::uint32_t reservedTwo = 0U;
};

static_assert(sizeof(ArchetypeFluidBatchUniforms) == 16U);

// Vertex and fragment uniform slot 1 for ArchetypeTranslucentFluid.{vert,frag}.slang (64 bytes).
struct alignas(16) ArchetypeTranslucentFluidPassUniforms {
    // xy: viewport origin in target pixels, zw: inverse opaque depth texture dimensions (1 / width, 1 / height).
    glm::vec4 viewportOriginAndInverseDepthSize{0.0f, 0.0f, 0.0f, 0.0f};
    // x: nearPlaneMeters, y: farPlaneMeters, z: useLinearHdrOutput (> 0.5), w: hasOpaqueSceneCopies (> 0.5).
    glm::vec4 projectionNearFarAndOutputFlags{0.1f, 100000.0f, 0.0f, 0.0f};
    // xyz: camera look unit vector in local chart axes, w: reserved.
    glm::vec4 cameraLookChartAndReserved{0.0f, 0.0f, -1.0f, 0.0f};
    // x: baseVertexOffset, y: viewportWidthPixels, z: viewportHeightPixels, w: reserved.
    glm::uvec4 viewportSizeAndOffsets{0U, 0U, 0U, 0U};
};

static_assert(sizeof(ArchetypeTranslucentFluidPassUniforms) == 64U);

} // namespace derivean::render::archetypeFluid
