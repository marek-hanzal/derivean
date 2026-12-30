#pragma once

#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuSlot.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <unordered_map>
#include <vector>

namespace derivean::render::terrainTileManager {

// Per-frame resolved, non-overlapping GPU draw batches produced atomically from resident TerrainTileGpuSlot entries.
struct TerrainTileDrawBatches {
    struct ResolveScratchState {
        std::vector<TerrainTileGpuSlot*> candidateCameraSlots;
        std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot*, TerrainTileBoundsKeyHash> uniqueSlotsByBounds;
        TerrainTileBoundsSet allCandidateBounds;
        std::vector<const TerrainTileGpuSlot*> finalEmittedCameraTiles;
        TerrainTileBoundsSet emittedCameraBoundsSet;
        TerrainTileBoundsSet emittedShadowBounds;
        TerrainTileBoundsSet fluidBoundsScratch;
        std::vector<const TerrainTileGpuSlot*> fluidMatchingSlotsScratch;

        void clear() noexcept {
            candidateCameraSlots.clear();
            uniqueSlotsByBounds.clear();
            allCandidateBounds.clear();
            finalEmittedCameraTiles.clear();
            emittedCameraBoundsSet.clear();
            emittedShadowBounds.clear();
            fluidBoundsScratch.clear();
            fluidMatchingSlotsScratch.clear();
        }
    };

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
    ResolveScratchState resolveScratch{};

    void clear() noexcept {
        cameraCdlodBatches.clear();
        shadowCdlodBatches.clear();
        cameraVolumetricBatches.clear();
        shadowVolumetricBatches.clear();
        opaqueFluidBatches.clear();
        translucentFluidBatches.clear();
        cameraArchetypeInstanceTiles.clear();
        shadowOnlyArchetypeInstanceTiles.clear();
        resolveScratch.clear();
        activeTileCount = 0U;
        activeCdlodTileCount = 0U;
        activeVolumetricTileCount = 0U;
        activeFluidTileCount = 0U;
        activeTriangleCount = 0U;
        activeDrawCallCount = 0U;
    }
};

} // namespace derivean::render::terrainTileManager
