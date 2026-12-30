#pragma once

#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "terrain-tile-manager/fn/BuildCdlodStitchedIndices.hpp"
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
    std::shared_ptr<const archetypeInstances::CompiledTileArchetypeInstances> previousInstances;
};

// Unified O(1) fixed-slot free-list GPU arenas (CDLOD + Fluid). Zero CPU vertex payloads are retained once a tile
// commits to GPU; a single <= 4 MiB transfer buffer streams uploads.
struct TerrainTileGpuArenaState {
    struct CdlodSolidArena {
        SDL_GPUBuffer* vertexStorageBuffer = nullptr;
        SDL_GPUBuffer* retiredVertexStorageBuffer = nullptr;
        std::uint32_t vertexCapacityCount = 0U;
        std::uint32_t previousVertexCapacityCount = 0U;
        std::uint32_t slotCapacityCount = 0U;
        std::uint32_t previousSlotCapacityCount = 0U;
        std::uint32_t allocatedSlotCount = 0U;
        std::uint32_t previousAllocatedSlotCount = 0U;
        std::vector<std::uint32_t> freeSlotIndices;
        std::vector<std::uint32_t> previousFreeSlotIndices;
        bool hasPendingMutation = false;
    };

    struct FluidVertexArena {
        SDL_GPUBuffer* vertexStorageBuffer = nullptr;
        SDL_GPUBuffer* retiredVertexStorageBuffer = nullptr;
        std::uint32_t vertexCapacityCount = 0U;
        std::uint32_t previousVertexCapacityCount = 0U;
        std::uint32_t slotCapacityCount = 0U;
        std::uint32_t previousSlotCapacityCount = 0U;
        std::uint32_t allocatedSlotCount = 0U;
        std::uint32_t previousAllocatedSlotCount = 0U;
        std::vector<std::uint32_t> freeSlotIndices;
        std::vector<std::uint32_t> previousFreeSlotIndices;
        bool hasPendingMutation = false;
    };

    SDL_GPUDevice* ownerDevice = nullptr;
    SDL_GPUTransferBuffer* sharedUploadTransferBuffer = nullptr;
    std::uint32_t sharedUploadTransferCapacityBytes = 0U;

    CdlodSolidArena cdlodArena{};
    detail::CdlodStaticIndexState staticCdlodIndexState{};
    FluidVertexArena opaqueFluidArena{};
    FluidVertexArena translucentFluidArena{};
    archetypeFluid::TileFluidStaticIndexState staticFluidIndexState{};

    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot, TerrainTileBoundsKeyHash> residentTiles;
    std::unordered_map<TerrainTileBoundsKey, std::shared_ptr<const archetypeInstances::CompiledTileArchetypeInstances>,
                       TerrainTileBoundsKeyHash>
        residentArchetypeInstances;
    std::vector<PendingTerrainTileSlotMutation> pendingSlotMutations;
    std::vector<TerrainTileBoundsKey> newlyCommittedBounds;
    std::vector<SDL_GPUBuffer*> deferredReleaseBuffers;
    std::size_t lastUploadedBytes = 0U;
};

} // namespace derivean::render::terrainTileManager
