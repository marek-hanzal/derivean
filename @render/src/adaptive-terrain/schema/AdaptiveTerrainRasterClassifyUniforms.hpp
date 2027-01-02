#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::adaptiveTerrain {

// Matches Slang AdaptiveTerrainRasterClassifyUniforms (32 bytes, 2 x 16B std140).
struct alignas(16) AdaptiveTerrainRasterClassifyUniforms {
    // x = passMode (0 = reset indirect queues, 1 = classify leaves), y = enableSoftwareRasterizer (0 or 1),
    // z = clearSoftwareVisibilityGroupCountX, w = reserved.
    glm::uvec4 modeAndClearGrid{0U, 1U, 1U, 0U};
    // x = maximumTriangleSpanPixels, y = maximumMeshletExtentPixels, z = nearPlaneMeters, w = reserved.
    glm::vec4 thresholdsAndNearPlane{2.5f, 48.0f, 0.06f, 0.0f};
};

static_assert(sizeof(AdaptiveTerrainRasterClassifyUniforms) == 32U &&
              alignof(AdaptiveTerrainRasterClassifyUniforms) == 16U);

} // namespace derivean::render::adaptiveTerrain
