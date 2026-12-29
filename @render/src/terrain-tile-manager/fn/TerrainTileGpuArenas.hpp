#pragma once

#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <memory>
#include <span>

namespace derivean::render::terrainTileManager {

void releaseTerrainTileGpuArenas(SDL_GPUDevice* device, TerrainTileGpuArenaState& arenaState) noexcept;

void invalidateTerrainTileGpuArenas(TerrainTileGpuArenaState& arenaState) noexcept;

// Uploads newly compiled tiles atomically (solid AND companion fluid together) into persistent grow-only LRU GPU
// arenas within uploadBudgetMilliseconds, compacting overflowing arenas with cycle=true and appending incrementally
// with cycle=false on steady frames.
[[nodiscard]] bool uploadTerrainTilesToGpuArenas(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledTerrainTile>> uploadCandidates, const TerrainTileCpuCacheMap& tileCache,
    const TerrainTileKeySet& hotTileKeys, std::uint64_t currentFrameNumber, bool allowProgressiveStreaming,
    double uploadBudgetMilliseconds, bool& deferredGpuUploadOut, double* recordedUploadMillisecondsOut = nullptr);

// Commits or transactionally rolls back pending arena appends/rebuilds after SDL command buffer submission.
void finishTerrainTileGpuArenaSubmission(TerrainTileGpuArenaState& arenaState, bool wasSubmitted) noexcept;

} // namespace derivean::render::terrainTileManager
