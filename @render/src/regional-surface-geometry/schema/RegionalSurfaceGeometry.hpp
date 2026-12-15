#pragma once

#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct RegionalSurfaceGeometry {
    // Shared storage buffer: uniform roofs, transition roofs, mixed roofs, heightfield roofs, gaps, exposed walls.
    std::vector<glm::vec4> drawWords;
    std::vector<glm::vec4> transitionRoofScratch;
    std::vector<glm::vec4> mixedRoofScratch;
    std::vector<glm::vec4> heightfieldRoofScratch;
    // Per gap (3 words): chunk word, (floor, ceiling, temperatureKelvin, cellIndex), (matteAlbedoRgb, occlusion).
    std::vector<glm::vec4> gapScratch;
    // Per wall (3 words): chartEdge, cornerElevationsMeters, (temperatureKelvin, packedMatteAlbedo, spacingMeters,
    // packedStitchHeightAndOcclusion).
    std::vector<glm::vec4> wallScratch;
    std::vector<glm::vec4> farWallScratch;
    std::vector<std::uint32_t> wallEndpointScratch;
    std::uint32_t chunkCount = 0U;
    std::uint32_t transitionChunkCount = 0U;
    std::uint32_t mixedChunkCount = 0U;
    std::uint32_t heightfieldChunkCount = 0U;
    std::uint32_t gapCount = 0U;
    std::uint32_t wallCount = 0U;
};

} // namespace derivean::render::world
