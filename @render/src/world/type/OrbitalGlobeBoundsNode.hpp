#pragma once

#include <glm/vec3.hpp>

#include <cstdint>

namespace derivean::render::world {

struct alignas(16) OrbitalGlobeBoundsNode {
    glm::vec3 minimumDirection{0.0f};
    std::uint32_t subtreeEnd = 0U;
    glm::vec3 maximumDirection{0.0f};
    std::uint32_t firstTriangleVertex = UINT32_MAX;
};
static_assert(sizeof(OrbitalGlobeBoundsNode) == 32U);

} // namespace derivean::render::world
