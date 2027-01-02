#pragma once

#include "planet-surface/schema/DynamicBoulderArchetypeRange.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct DynamicBoulderAtlasData {
    // Packed as two float4 words per vertex: (positionMeters, textureCoordinateU) and (unitNormal, textureCoordinateV).
    std::vector<glm::vec4> packedVertexWords;
    std::vector<std::uint16_t> triangleIndices;
    std::array<DynamicBoulderArchetypeRange, dynamicBoulderArchetypeCount> archetypeRanges{};
    std::uint32_t totalVertexCount = 0U;
    std::uint32_t totalTriangleCount = 0U;
    std::uint32_t maximumArchetypeIndexCount = 0U;
};

} // namespace derivean::render::world
