#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// GPU vertex/index arena allocation record and curved world-chart culling bounds for one uploaded 16^3 volumetric
// brick.
struct VolumetricTerrainGpuBrickSlot {
    engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey key{};
    std::uint32_t firstVertex = 0U;
    std::uint32_t vertexCount = 0U;
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
    std::uint32_t paddedIndexCount = 0U;
    glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
    std::uint64_t lastUsedFrame = 0U;
    bool staleContent = false;
};

} // namespace derivean::render::world
