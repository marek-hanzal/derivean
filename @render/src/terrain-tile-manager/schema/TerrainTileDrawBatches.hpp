#pragma once

#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::terrainTileManager {

// Per-frame resolved, non-overlapping GPU draw batches produced atomically from resident TerrainTileGpuSlot entries.
struct TerrainTileDrawBatches {
    struct CdlodDrawBatch {
        std::uint32_t firstVertex = 0U;
        std::uint32_t firstIndex = 0U;
        std::uint32_t indexCount = 0U;
        float morphStartDistanceMeters = 0.0f;
        float morphEndDistanceMeters = 1.0f;
        glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
        glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
        bool hasCurvedBounds = false;
    };

    struct VolumetricDrawBatch {
        std::uint32_t firstVertex = 0U;
        std::uint32_t firstIndex = 0U;
        std::uint32_t indexCount = 0U;
        glm::vec3 minimumCurvedMeters{0.0f, 0.0f, 0.0f};
        glm::vec3 maximumCurvedMeters{0.0f, 0.0f, 0.0f};
    };

    glm::vec2 observerChartMeters{0.0f, 0.0f};
    float observerAltitudeMeters = 0.0f;

    std::vector<CdlodDrawBatch> cameraCdlodBatches;
    std::vector<CdlodDrawBatch> shadowCdlodBatches;
    std::vector<VolumetricDrawBatch> cameraVolumetricBatches;
    std::vector<VolumetricDrawBatch> shadowVolumetricBatches;
    std::vector<archetypeFluid::TileFluidDrawBatch> opaqueFluidBatches;
    std::vector<archetypeFluid::TileFluidDrawBatch> translucentFluidBatches;
    std::vector<const archetypeInstances::CompiledTileArchetypeInstances*> cameraArchetypeInstanceTiles;
    std::vector<const archetypeInstances::CompiledTileArchetypeInstances*> shadowOnlyArchetypeInstanceTiles;

    std::size_t activeTileCount = 0U;
    std::size_t activeCdlodTileCount = 0U;
    std::size_t activeVolumetricTileCount = 0U;
    std::size_t activeFluidTileCount = 0U;
    std::size_t activeTriangleCount = 0U;
    std::size_t activeDrawCallCount = 0U;

    void clear() noexcept {
        cameraCdlodBatches.clear();
        shadowCdlodBatches.clear();
        cameraVolumetricBatches.clear();
        shadowVolumetricBatches.clear();
        opaqueFluidBatches.clear();
        translucentFluidBatches.clear();
        cameraArchetypeInstanceTiles.clear();
        shadowOnlyArchetypeInstanceTiles.clear();
        activeTileCount = 0U;
        activeCdlodTileCount = 0U;
        activeVolumetricTileCount = 0U;
        activeFluidTileCount = 0U;
        activeTriangleCount = 0U;
        activeDrawCallCount = 0U;
    }
};

} // namespace derivean::render::terrainTileManager
