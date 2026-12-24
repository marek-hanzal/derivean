#pragma once

#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct RegionalSurfaceGeometry {
    // Shared storage buffer: uniform roofs, transition roofs, continuous heightfield roofs, gaps, and Pass 2 water.
    std::vector<glm::vec4> drawWords;
    std::vector<glm::vec4> transitionRoofScratch;
    std::vector<glm::vec4> heightfieldRoofScratch;
    // Per gap (3 words): chunk word, (floor, ceiling, temperatureKelvin, cellIndex), (matteAlbedoRgb, occlusion).
    std::vector<glm::vec4> gapScratch;
    std::vector<glm::vec4> waterSurfaceScratch;
    std::uint32_t chunkCount = 0U;
    std::uint32_t transitionChunkCount = 0U;
    std::uint32_t heightfieldChunkCount = 0U;
    std::uint32_t gapCount = 0U;
    std::uint32_t waterSurfaceChunkCount = 0U;
};

} // namespace derivean::render::world
