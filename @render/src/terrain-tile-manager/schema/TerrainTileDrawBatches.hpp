#pragma once

#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::terrainTileManager {

// Per-frame resolved, non-overlapping GPU draw batches produced atomically from resident TerrainTileGpuSlot entries.
struct TerrainTileDrawBatches {
    struct VolumetricDrawBatch {
        std::uint32_t firstVertex = 0U;
        std::uint32_t firstIndex = 0U;
        std::uint32_t indexCount = 0U;
        glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
        glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
    };

    struct MeshletDrawBatch {
        std::uint32_t firstVertex = 0U;
        std::uint32_t firstIndex = 0U;
        std::uint32_t indexCount = 0U;
        std::uint32_t shellBlockIndex = 0xFFFFFFFFU;
        glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
        glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
        bool hasCurvedBounds = false;
    };

    std::vector<VolumetricDrawBatch> cameraVolumetricBatches;
    std::vector<VolumetricDrawBatch> shadowVolumetricBatches;
    std::vector<MeshletDrawBatch> meshletBatches;
    std::vector<archetypeFluid::TileFluidDrawBatch> opaqueFluidBatches;
    std::vector<archetypeFluid::TileFluidDrawBatch> translucentFluidBatches;

    std::size_t activeTileCount = 0U;
    std::size_t activeVolumetricTileCount = 0U;
    std::size_t activeMeshletTileCount = 0U;
    std::size_t activeFluidTileCount = 0U;

    void clear() noexcept {
        cameraVolumetricBatches.clear();
        shadowVolumetricBatches.clear();
        meshletBatches.clear();
        opaqueFluidBatches.clear();
        translucentFluidBatches.clear();
        activeTileCount = 0U;
        activeVolumetricTileCount = 0U;
        activeMeshletTileCount = 0U;
        activeFluidTileCount = 0U;
    }
};

} // namespace derivean::render::terrainTileManager
