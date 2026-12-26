#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuBrickSlot.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {

// Persistent GPU vertex storage buffer and 16-bit index buffer arena with transactional rollback on submission failure.
struct VolumetricTerrainGpuArenaState {
    SDL_GPUBuffer* vertexStorageBuffer = nullptr;
    SDL_GPUBuffer* indexBuffer = nullptr;
    SDL_GPUTransferBuffer* transferBuffer = nullptr;
    std::uint32_t vertexCapacityCount = 0U;
    std::uint32_t indexCapacityCount = 0U;
    std::uint32_t transferCapacityBytes = 0U;
    std::uint32_t vertexHighWaterCount = 0U;
    std::uint32_t indexHighWaterCount = 0U;
    std::unordered_map<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey, VolumetricTerrainGpuBrickSlot,
                       engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKeyHash>
        residentBricks;
    std::vector<engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey> pendingAppendedKeys;
    std::uint32_t previousVertexHighWaterCount = 0U;
    std::uint32_t previousIndexHighWaterCount = 0U;
    bool hasPendingIncrementalUpload = false;
    bool hasPendingFullRebuild = false;
    bool requiresFullRebuild = false;
    std::size_t lastUploadedBytes = 0U;
};

} // namespace derivean::render::world
