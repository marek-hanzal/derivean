#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches GlobeHierarchyNodeRecord in ThermalGlobeUniforms.slang.
struct alignas(16) GlobeHierarchyNodeRecord {
    glm::vec4 centroidAndLeafFlag{0.0f, 1.0f, 0.0f, 1.0f};
    glm::uvec4 childOrLeafIndices{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GlobeHierarchyNodeRecord) == 32U);

} // namespace derivean::render::world
