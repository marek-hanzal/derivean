#pragma once

#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>

namespace derivean::render::terrainTileManager {

void releaseTerrainTileGpuArenas(SDL_GPUDevice* device, TerrainTileGpuArenaState& arenaState) noexcept;
void invalidateTerrainTileGpuArenas(TerrainTileGpuArenaState& arenaState) noexcept;

[[nodiscard]] bool uploadTerrainTilesToGpuArenas(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledTerrainTile>> uploadCandidates, const TerrainTileBoundsSet& hotBounds,
    std::uint64_t currentFrameNumber, bool allowProgressiveStreaming, double uploadBudgetMilliseconds,
    bool& deferredGpuUploadOut, double* recordedUploadMillisecondsOut = nullptr);

void finishTerrainTileGpuArenaSubmission(TerrainTileGpuArenaState& arenaState, bool wasSubmitted) noexcept;

[[nodiscard]] std::size_t computeAllocatedTerrainTileGpuBytes(const TerrainTileGpuArenaState& arenaState) noexcept;

} // namespace derivean::render::terrainTileManager
