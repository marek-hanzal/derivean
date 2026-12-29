#pragma once

#include <cstdint>

namespace derivean::render::archetypeInstances {

// Indexed draw slice for one procedural untextured category base mesh inside the shared static GPU mesh buffer.
struct ArchetypeInstanceMeshRange {
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
    std::uint32_t firstVertex = 0U;
    std::uint32_t vertexCount = 0U;
};

} // namespace derivean::render::archetypeInstances
