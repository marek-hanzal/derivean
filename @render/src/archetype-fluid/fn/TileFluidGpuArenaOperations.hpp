#pragma once

#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>

namespace derivean::render::archetypeFluid {

void releaseTileFluidGpuArena(SDL_GPUDevice* device, TileFluidGpuArenaState& arenaState) noexcept;

void invalidateTileFluidGpuArena(TileFluidGpuArenaState& arenaState) noexcept;

// Uploads missing compiled tiles into the persistent LRU GPU vertex storage arena via incremental partial copies
// (0 bytes uploaded on steady-state frames) with strict wall-clock and byte budgets and automatic compaction rebuild.
[[nodiscard]] bool uploadArchetypeFluidTilesToArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTiles, std::uint64_t currentFrameNumber,
    std::size_t maximumUploadBytesPerFrame, double uploadBudgetMilliseconds, bool* hasDeferredUploadOut = nullptr,
    double* recordedUploadMillisecondsOut = nullptr);

// Uploads both opaque and translucent active fluid tile lists within a shared progressive frame byte and time budget.
[[nodiscard]] bool uploadFluidPassArenas(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TileFluidGpuArenaState& opaqueArena,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeOpaqueTiles,
    TileFluidGpuArenaState& translucentArena,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> activeTranslucentTiles,
    std::uint64_t currentFrameNumber, bool allowProgressiveStreaming, double uploadBudgetMilliseconds,
    bool& deferredGpuUploadPendingOut, std::size_t& lastUploadedGeometryBytesOut);

// Commits or transactionally rolls back pending GPU arena mutations after SDL command buffer submission.
void finishTileFluidGpuArenaSubmission(TileFluidGpuArenaState& arenaState, bool wasSubmitted) noexcept;

} // namespace derivean::render::archetypeFluid
