#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches GlobeDelaunayTriangleRecord in ThermalGlobeUniforms.slang.
struct alignas(16) GlobeDelaunayTriangleRecord {
    glm::uvec4 vertexIndicesAndPadding{0U, 0U, 0U, 0U};
    glm::uvec4 neighborTriangleIndicesAndPadding{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GlobeDelaunayTriangleRecord) == 32U);

} // namespace derivean::render::world
