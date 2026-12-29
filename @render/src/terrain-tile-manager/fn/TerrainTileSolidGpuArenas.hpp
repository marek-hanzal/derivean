#pragma once

#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuSlot.hpp"
#include "terrain-tile-manager/schema/TerrainTileKey.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <memory>
#include <span>
#include <unordered_map>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] bool uploadOrCompactVolumetricArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledTerrainTile>> incomingTiles, const TerrainTileCpuCacheMap& tileCache,
    const TerrainTileKeySet& hotTileKeys,
    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot::VolumetricSolidSlot, TerrainTileKeyHash>& stagedSlotsOut,
    std::size_t& uploadedBytesInOut);

[[nodiscard]] bool uploadOrCompactMeshletArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledTerrainTile>> incomingTiles, const TerrainTileCpuCacheMap& tileCache,
    const TerrainTileKeySet& hotTileKeys,
    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot::MeshletSolidSlot, TerrainTileKeyHash>& stagedSlotsOut,
    std::size_t& uploadedBytesInOut);

} // namespace derivean::render::terrainTileManager::detail
