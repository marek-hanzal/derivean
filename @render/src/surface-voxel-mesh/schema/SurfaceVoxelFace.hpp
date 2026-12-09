#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) SurfaceVoxelFace {
    glm::vec4 footprintMeters; // Minimum east/south, then maximum east/south.
    glm::vec4 elevationsAndMaterial; // Bottom, top, exposed normal sign, material region.
};

static_assert(sizeof(SurfaceVoxelFace) == 32U);

} // namespace derivean::render::world
