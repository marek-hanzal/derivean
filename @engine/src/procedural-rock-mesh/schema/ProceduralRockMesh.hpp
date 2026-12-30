#pragma once

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::proceduralRockMesh {

inline constexpr double defaultProceduralRockCreaseAngleDegrees = 32.0;

struct ProceduralRockVertex {
    glm::vec3 positionMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 unitNormal{0.0f, 1.0f, 0.0f};
    glm::vec2 localTextureCoordinates{0.0f, 0.0f};
};

struct ProceduralRockMesh {
    std::vector<ProceduralRockVertex> vertices;
    std::vector<std::uint32_t> triangleIndices;
};

} // namespace derivean::engine::proceduralRockMesh
