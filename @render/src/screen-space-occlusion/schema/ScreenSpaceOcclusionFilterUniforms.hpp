#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Uniform payload for the half-resolution depth-aware cross-bilateral screen-space occlusion filter pass.
struct alignas(16) ScreenSpaceOcclusionFilterUniforms {
    // xy = inverseHalfResolutionSizePixels, z = distanceFadeEndMeters, w = reserved.
    glm::vec4 inverseHalfSizeAndFadeEnd{1.0f, 1.0f, 180.0f, 0.0f};
    // xy = halfResolutionDimensionsPixels, zw = reserved.
    glm::uvec4 halfResolutionDimensions{1U, 1U, 0U, 0U};
};

static_assert(sizeof(ScreenSpaceOcclusionFilterUniforms) == 32U);

} // namespace derivean::render::world
