#pragma once

#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuSlot.hpp"
#include "terrain-tile-manager/schema/TerrainTileKey.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::terrainTileManager {

// Unified persistent grow-only LRU GPU arena collection covering volumetric solid, meshlet solid + stratigraphic shell
// blocks, opaque fluid, translucent fluid, and the shared static 16-variant fluid stitched index buffer.
struct TerrainTileGpuArenaState {
    struct VolumetricSolidArena {
        SDL_GPUBuffer* vertexStorageBuffer = nullptr;
        SDL_GPUBuffer* indexBuffer = nullptr;
        SDL_GPUTransferBuffer* transferBuffer = nullptr;
        std::uint32_t vertexCapacityCount = 0U;
        std::uint32_t indexCapacityCount = 0U;
        std::uint32_t transferCapacityBytes = 0U;
        std::uint32_t vertexHighWaterCount = 0U;
        std::uint32_t indexHighWaterCount = 0U;
        std::uint32_t previousVertexHighWaterCount = 0U;
        std::uint32_t previousIndexHighWaterCount = 0U;
        bool hasPendingIncrementalUpload = false;
        bool hasPendingFullRebuild = false;
        bool requiresFullRebuild = false;
    };

    struct MeshletSolidArena {
        SDL_GPUBuffer* vertexStorageBuffer = nullptr;
        SDL_GPUBuffer* indexBuffer = nullptr;
        SDL_GPUBuffer* shellBlocksStorageBuffer = nullptr;
        SDL_GPUTransferBuffer* transferBuffer = nullptr;
        std::uint32_t vertexCapacityCount = 0U;
        std::uint32_t indexCapacityCount = 0U;
        std::uint32_t shellBlockCapacityCount = 0U;
        std::uint32_t transferCapacityBytes = 0U;
        std::uint32_t vertexHighWaterCount = 0U;
        std::uint32_t indexHighWaterCount = 0U;
        std::uint32_t shellBlockHighWaterCount = 0U;
        std::uint32_t previousVertexHighWaterCount = 0U;
        std::uint32_t previousIndexHighWaterCount = 0U;
        std::uint32_t previousShellBlockHighWaterCount = 0U;
        bool hasPendingIncrementalUpload = false;
        bool hasPendingFullRebuild = false;
        bool requiresFullRebuild = false;
    };

    struct FluidVertexArena {
        SDL_GPUBuffer* vertexStorageBuffer = nullptr;
        SDL_GPUTransferBuffer* transferBuffer = nullptr;
        std::uint32_t vertexCapacityCount = 0U;
        std::uint32_t transferCapacityBytes = 0U;
        std::uint32_t vertexHighWaterCount = 0U;
        std::uint32_t previousVertexHighWaterCount = 0U;
        bool hasPendingIncrementalUpload = false;
        bool hasPendingFullRebuild = false;
        bool requiresFullRebuild = false;
    };

    VolumetricSolidArena volumetricArena{};
    MeshletSolidArena meshletArena{};
    FluidVertexArena opaqueFluidArena{};
    FluidVertexArena translucentFluidArena{};
    archetypeFluid::TileFluidStaticIndexState staticFluidIndexState{};

    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot, TerrainTileKeyHash> residentTiles;
    std::vector<TerrainTileKey> pendingAppendedKeys;
    std::size_t lastUploadedBytes = 0U;
};

} // namespace derivean::render::terrainTileManager
