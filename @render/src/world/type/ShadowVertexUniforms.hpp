#pragma once

#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// Vertex uniforms for GPU vertex-pulling heightfield shadow cascade pass (`SurfaceShadowGpu.vert.slang`).
struct alignas(16) ShadowVertexUniforms {
    glm::mat4 lightViewProjectionMatrix{1.0f};
    glm::vec4 domainParameters{0.0f};       // x = cellSpacingMeters, y = referenceDepthMeters, z = verticalQuantizationMeters, w = planetRadiusMeters
    glm::vec4 remainderAndSeamParams{0.0f}; // x = remainderEastMeters, y = remainderNorthMeters, z = planetReferenceFluidDepthMeters, w = d0HalfSpanMeters
    glm::vec4 innerExclusionBounds{0.0f};   // x = minEast, y = maxEast, z = minWorldSouth, w = maxWorldSouth (only when innerExclusionEnabled != 0)
    std::uint32_t domainIndex = 0U;
    std::uint32_t cellStride = 1U;
    std::uint32_t startEastCell = 0U;
    std::uint32_t startNorthCell = 0U;
    std::uint32_t quadCountEast = 0U;
    std::uint32_t quadCountNorth = 0U;
    std::uint32_t horizonSeamTriangleCount = 0U;
    std::uint32_t innerExclusionEnabled = 0U;
    glm::uvec4 rigidSurfaceMaterialSlots{0U};
};
static_assert(sizeof(ShadowVertexUniforms) == 160U);

} // namespace derivean::render::world
