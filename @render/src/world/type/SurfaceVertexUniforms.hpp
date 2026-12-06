#pragma once

#include <cstdint>
#include <glm/mat4x4.hpp>

namespace derivean::render::world {

struct SurfaceVertexUniforms {
    glm::mat4 viewProjectionMatrix{1.0f};
    std::uint32_t maximumQuadCapacity = 2000000U;
    std::uint32_t reservedPadding0 = 0U;
    std::uint32_t reservedPadding1 = 0U;
    std::uint32_t reservedPadding2 = 0U;
};

} // namespace derivean::render::world
