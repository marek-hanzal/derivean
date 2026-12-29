#pragma once

#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "terrain-tile-manager/fn/BuildCdlodStitchedIndices.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuSlot.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <unordered_map>
#include <vector>

namespace derivean::render::terrainTileManager {

struct PendingTerrainTileSlotMutation {
    TerrainTileBoundsKey boundsKey{};
    std::optional<TerrainTileGpuSlot> previousSlot;
};

// Unified persistent grow-only LRU GPU arena collection keyed purely by spatial TerrainTileBoundsKey so live overlay
// revision ticks keep rev N slots resident and rendering until rev N+1 swaps in atomically.
struct TerrainTileGpuArenaState {
    struct CdlodSolidArena {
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

    CdlodSolidArena cdlodArena{};
    detail::CdlodStaticIndexState staticCdlodIndexState{};
    VolumetricSolidArena volumetricArena{};
    FluidVertexArena opaqueFluidArena{};
    FluidVertexArena translucentFluidArena{};
    archetypeFluid::TileFluidStaticIndexState staticFluidIndexState{};

    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot, TerrainTileBoundsKeyHash> residentTiles;
    std::unordered_map<TerrainTileBoundsKey, std::shared_ptr<const CompiledTerrainTile>, TerrainTileBoundsKeyHash>
        residentTilePayloads;
    std::vector<PendingTerrainTileSlotMutation> pendingSlotMutations;
    std::size_t lastUploadedBytes = 0U;
};

} // namespace derivean::render::terrainTileManager
