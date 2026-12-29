#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/schema/ArchetypeInstanceMeshRange.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::archetypeInstances {

// CPU-built deterministic untextured 3D base mesh library covering all 6 canonical micro-clutter categories (1U..6U),
// uploaded once to a single shared static GPU vertex storage buffer and 16-bit index buffer.
struct ArchetypeInstanceMeshLibrary {
    std::vector<glm::vec4> packedVertexWords;
    std::vector<std::uint16_t> triangleIndices;
    std::array<ArchetypeInstanceMeshRange, archetypeInstanceCategoryCount> categoryRanges{};
    std::uint32_t totalVertexCount = 0U;
    std::uint32_t totalTriangleCount = 0U;

    [[nodiscard]] bool valid() const noexcept {
        return !packedVertexWords.empty() && !triangleIndices.empty() && totalVertexCount > 0U &&
               totalTriangleCount > 0U;
    }
};

} // namespace derivean::render::archetypeInstances
