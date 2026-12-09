#pragma once

#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct RegionalSurfaceGeometry {
    // Shared storage buffer: uniform roofs, transition roofs, mixed roofs, then exposed walls.
    std::vector<glm::vec4> drawWords;
    std::vector<glm::vec4> transitionRoofScratch;
    std::vector<glm::vec4> mixedRoofScratch;
    std::vector<glm::vec4> wallScratch;
    std::uint32_t chunkCount = 0U;
    std::uint32_t transitionChunkCount = 0U;
    std::uint32_t mixedChunkCount = 0U;
    std::uint32_t wallCount = 0U;
};

} // namespace derivean::render::world
