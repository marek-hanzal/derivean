#include "surface/color/fn/ExtendLocalColorDepthRange.hpp"

namespace derivean::render::world {

glm::mat4 extendLocalColorDepthRange(glm::mat4 viewProjection) noexcept {
    // A constant homogeneous W identifies orthographic projections used by depth readback.
    if (viewProjection[0][3] == 0.0f && viewProjection[1][3] == 0.0f && viewProjection[2][3] == 0.0f) {
        return viewProjection;
    }
    for (glm::length_t column = 0; column < viewProjection.length(); ++column) {
        viewProjection[column][2] *= localSurfaceColorDepthScale;
    }
    return viewProjection;
}

} // namespace derivean::render::world
