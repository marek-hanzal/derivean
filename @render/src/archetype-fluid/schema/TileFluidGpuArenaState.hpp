#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/schema/ArchetypeFluidTileKey.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::archetypeFluid {

struct FluidStitchedIndexRange {
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
};

struct TileFluidStaticIndexState {
    SDL_GPUBuffer* indexBuffer = nullptr;
    SDL_GPUTransferBuffer* stagingTransferBuffer = nullptr;
    std::array<FluidStitchedIndexRange, archetypeFluidCoarseEdgeVariantCount> variantRanges{};
    std::uint32_t totalPaddedIndexCount = 0U;
    bool initialized = false;
    bool pendingInitialization = false;
};

struct TileFluidGpuSlot {
    ArchetypeFluidTileKey key{};
    std::uint32_t firstVertex = 0U;
    std::uint32_t vertexCount = 0U;
    std::uint64_t lastUsedFrame = 0U;
};

struct TileFluidDrawBatch {
    std::uint32_t firstVertex = 0U;
    std::uint32_t firstIndex = 0U;
    std::uint32_t indexCount = 0U;
};

// Persistent LRU GPU vertex storage arena with transactional rollback on failed command-buffer submission.
struct TileFluidGpuArenaState {
    SDL_GPUBuffer* vertexStorageBuffer = nullptr;
    SDL_GPUTransferBuffer* transferBuffer = nullptr;
    std::uint32_t vertexCapacityCount = 0U;
    std::uint32_t transferCapacityBytes = 0U;
    std::uint32_t vertexHighWaterCount = 0U;
    std::unordered_map<ArchetypeFluidTileKey, TileFluidGpuSlot, ArchetypeFluidTileKeyHash> residentSlots;
    std::vector<ArchetypeFluidTileKey> pendingAppendedKeys;
    std::uint32_t previousVertexHighWaterCount = 0U;
    bool hasPendingIncrementalUpload = false;
    bool hasPendingFullRebuild = false;
    bool requiresFullRebuild = false;
    std::size_t lastUploadedBytes = 0U;
};

} // namespace derivean::render::archetypeFluid
