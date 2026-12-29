#pragma once

#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <vector>

namespace derivean::render::archetypeFluid {

void releaseTileFluidGpuArena(SDL_GPUDevice* device, TileFluidGpuArenaState& arenaState) noexcept;

void invalidateTileFluidGpuArena(TileFluidGpuArenaState& arenaState) noexcept;

// Uploads missing compiled tiles into the persistent LRU GPU vertex/index arena via incremental partial copies
// (0 bytes uploaded on steady-state frames) with strict wall-clock and byte budgets and automatic compaction rebuild.
[[nodiscard]] bool uploadArchetypeFluidTilesToArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles, std::uint64_t currentFrameNumber,
    std::size_t maximumUploadBytesPerFrame, double uploadBudgetMilliseconds, bool* hasDeferredUploadOut = nullptr,
    double* recordedUploadMillisecondsOut = nullptr);

// Collects GPU draw batches for all active tiles currently resident in arenaState.
void collectDrawableTileFluidBatches(
    const TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles,
    std::vector<TileFluidDrawBatch>& drawBatchesOut);

// Commits or transactionally rolls back pending GPU arena mutations after SDL command buffer submission.
void finishTileFluidGpuArenaSubmission(TileFluidGpuArenaState& arenaState, bool wasSubmitted) noexcept;

} // namespace derivean::render::archetypeFluid
