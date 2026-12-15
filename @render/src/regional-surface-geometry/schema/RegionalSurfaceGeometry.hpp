#pragma once

#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct RegionalSurfaceGeometry {
    // Shared storage buffer: uniform roofs, transition roofs, mixed roofs, gaps, split corner heights, exposed walls.
    std::vector<glm::vec4> drawWords;
    std::vector<glm::vec4> transitionRoofScratch;
    std::vector<glm::vec4> mixedRoofScratch;
    // Per gap (3 words): chunk word, (floor, ceiling, temperatureKelvin, cellIndex), (matteAlbedoRgb, 0).
    std::vector<glm::vec4> gapScratch;
    // Per wall (4 words): chartEdge, stitchOffsets, (lower, upper, temperatureKelvin, cornerIndex), (matteAlbedoRgb,
    // 0).
    std::vector<glm::vec4> wallScratch;
    std::vector<glm::vec4> farWallScratch;
    std::vector<std::uint32_t> wallEndpointScratch;
    std::uint32_t chunkCount = 0U;
    std::uint32_t transitionChunkCount = 0U;
    std::uint32_t mixedChunkCount = 0U;
    std::uint32_t gapCount = 0U;
    std::uint32_t wallCount = 0U;
};

} // namespace derivean::render::world
