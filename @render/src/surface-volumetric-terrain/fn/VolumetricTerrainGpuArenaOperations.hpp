#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuArenaState.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <memory>
#include <span>

namespace derivean::render::world {

void releaseVolumetricTerrainGpuArena(SDL_GPUDevice* device, VolumetricTerrainGpuArenaState& arenaState) noexcept;

void invalidateVolumetricTerrainGpuArenaResidentSlots(VolumetricTerrainGpuArenaState& arenaState) noexcept;

// Uploads newly built 3D volumetric bricks into the persistent GPU vertex/index arena via incremental partial copies
// (0 bytes uploaded on steady-state frames) with automatic compaction rebuild on capacity pressure.
[[nodiscard]] bool uploadVolumetricTerrainBricksToArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, VolumetricTerrainGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh>> activeMeshes,
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickCache& brickCache, double planetRadiusMeters,
    std::uint64_t currentFrameNumber);

// Commits or transactionally rolls back pending GPU arena allocations after SDL command buffer submission.
void finishVolumetricTerrainGpuArenaSubmission(VolumetricTerrainGpuArenaState& arenaState, bool wasSubmitted) noexcept;

} // namespace derivean::render::world
