#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::terrainTileManager {

// Drawable vertical-slab slice inside one volumetric tile's contiguous vertex and padded-index payload.
struct VolumetricSolidSubDraw {
    std::uint32_t localFirstVertex = 0U;
    std::uint32_t localFirstIndex = 0U;
    std::uint32_t triangleIndexCount = 0U;
    glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
};

} // namespace derivean::render::terrainTileManager
