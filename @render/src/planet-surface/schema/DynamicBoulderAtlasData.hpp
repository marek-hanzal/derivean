#pragma once

#include "planet-surface/schema/DynamicBoulderArchetypeRange.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct DynamicBoulderAtlasData {
    // Packed as one 16-byte float4 word per vertex (-50% vs 32B): xyz = positionMeters, w = bit_cast<float>(snorm16x2
    // Cigolle et al. 2014 octahedral unitNormal).
    std::vector<glm::vec4> packedVertexWords;
    std::vector<std::uint16_t> triangleIndices;
    std::array<DynamicBoulderArchetypeRange, dynamicBoulderArchetypeCount> archetypeRanges{};
    std::uint32_t totalVertexCount = 0U;
    std::uint32_t totalTriangleCount = 0U;
    std::uint32_t maximumArchetypeIndexCount = 0U;
};

} // namespace derivean::render::world
