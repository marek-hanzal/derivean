#pragma once

#include "terrain-tile-manager/fn/TerrainTileGpuCompaction.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/TerrainTileBoundsKey.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuSlot.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <span>
#include <unordered_map>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] bool uploadOrCompactCdlodArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    std::span<const CompiledTilePointer> incomingTiles, const TerrainTileBoundsSet& incomingBounds,
    const TerrainTileBoundsSet& hotBounds,
    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::CdlodSolidSlot, TerrainTileBoundsKeyHash>&
        stagedSlotsOut,
    std::size_t& uploadedBytesInOut);

[[nodiscard]] bool uploadOrCompactVolumetricArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    std::span<const CompiledTilePointer> incomingTiles, const TerrainTileBoundsSet& incomingBounds,
    const TerrainTileBoundsSet& hotBounds,
    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::VolumetricSolidSlot, TerrainTileBoundsKeyHash>&
        stagedSlotsOut,
    std::size_t& uploadedBytesInOut);

} // namespace derivean::render::terrainTileManager::detail
