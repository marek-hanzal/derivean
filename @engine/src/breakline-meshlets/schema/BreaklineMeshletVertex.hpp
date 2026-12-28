#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::breaklineMeshlets {

// Output vertex of a compiled Band B breakline-aligned adaptive meshlet in chart coordinates (east, elevation, south).
struct BreaklineMeshletVertex {
    glm::vec3 positionMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 unitNormal{0.0f, 1.0f, 0.0f};
    std::uint8_t breaklineFeatureMask = 0U;
    std::uint8_t boundaryEdgeMask = 0U;
    std::uint8_t steepShellWallFlag = 0U;
};

} // namespace derivean::engine::breaklineMeshlets
