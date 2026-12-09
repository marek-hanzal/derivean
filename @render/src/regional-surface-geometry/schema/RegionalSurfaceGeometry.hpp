#pragma once

#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct RegionalSurfaceGeometry {
    // Shared storage buffer: two float4 words per chunk, then four per wall.
    std::vector<glm::vec4> drawWords;
    std::vector<glm::vec4> wallScratch;
    std::uint32_t chunkCount = 0U;
    std::uint32_t wallCount = 0U;
};

} // namespace derivean::render::world
