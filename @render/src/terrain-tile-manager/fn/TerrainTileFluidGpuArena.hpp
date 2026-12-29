#pragma once

#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuBufferTransfer.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuCompaction.hpp"
#include "terrain-tile-manager/schema/CachedTerrainTileEntry.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuSlot.hpp"
#include "terrain-tile-manager/schema/TerrainTileKey.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] inline bool uploadOrCompactFluidArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    TerrainTileGpuArenaState::FluidVertexArena& arena, archetypeFluid::ArchetypeFluidPassKind passKind,
    std::span<const CompiledTilePointer> incomingTiles, const TerrainTileCpuCacheMap& tileCache,
    const TerrainTileKeySet& hotTileKeys,
    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot::FluidSlot, TerrainTileKeyHash>& stagedSlotsOut,
    std::size_t& uploadedBytesInOut) {
    if (incomingTiles.empty() && !arena.requiresFullRebuild) {
        return true;
    }
    std::uint64_t incomingVertices = 0U;
    for (const auto& tile : incomingTiles) {
        incomingVertices += tile->fluidTile.vertices.size();
    }
    const std::size_t existingFluidCount = countResidentArenaTiles(
        arenaState, [passKind](const TerrainTileGpuSlot& slot) noexcept {
            return slot.fluidSlot.resident && slot.fluidSlot.passKind == passKind;
        });
    const bool mustCompact =
        arena.vertexStorageBuffer == nullptr || arena.requiresFullRebuild ||
        static_cast<std::uint64_t>(arena.vertexHighWaterCount) + incomingVertices > arena.vertexCapacityCount ||
        existingFluidCount + incomingTiles.size() > fluidMaximumResidentTiles;

    if (!mustCompact) {
        arena.previousVertexHighWaterCount = arena.vertexHighWaterCount;
        std::size_t batchBytes = 0U;
        if (!uploadContiguousFluidTiles(device, commandBuffer, arena, incomingTiles, arena.vertexHighWaterCount, false,
                                        batchBytes)) {
            return false;
        }
        for (const auto& tile : incomingTiles) {
            recordFluidSubSlot(*tile, arena.vertexHighWaterCount, stagedSlotsOut[tile->key]);
        }
        arena.hasPendingIncrementalUpload = true;
        uploadedBytesInOut += batchBytes;
        return true;
    }

    std::vector<CompiledTilePointer> compactedBatch(incomingTiles.begin(), incomingTiles.end());
    const auto retainedLimitVertices = static_cast<std::uint64_t>(
        static_cast<double>(fluidMaximumVertexCapacity) * arenaCompactionRetainedCapacityFraction);
    std::uint64_t totalVertices = incomingVertices;
    TerrainTileKeySet survivedExistingKeys;
    const auto existingTiles = collectPrioritizedExistingArenaTiles(
        arenaState, tileCache, hotTileKeys, [passKind](const TerrainTileGpuSlot& slot) noexcept {
            return slot.fluidSlot.resident && slot.fluidSlot.passKind == passKind;
        });
    for (const auto& existingTile : existingTiles) {
        const std::uint64_t nextVertices = totalVertices + existingTile->fluidTile.vertices.size();
        if (nextVertices > retainedLimitVertices || compactedBatch.size() >= fluidMaximumResidentTiles) {
            continue;
        }
        totalVertices = nextVertices;
        survivedExistingKeys.insert(existingTile->key);
        compactedBatch.push_back(existingTile);
    }
    if (compactedBatch.empty()) {
        arena.vertexHighWaterCount = 0U;
        arena.requiresFullRebuild = false;
        return true;
    }
    if (!ensureGrowOnlyGpuBuffer(device, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                 static_cast<std::uint32_t>(sizeof(archetypeFluid::ArchetypeFluidGpuVertex)),
                                 static_cast<std::uint32_t>(totalVertices), fluidInitialVertexCapacity,
                                 fluidMaximumVertexCapacity, arena.vertexStorageBuffer, arena.vertexCapacityCount)) {
        arena.requiresFullRebuild = true;
        return false;
    }
    std::size_t batchBytes = 0U;
    if (!uploadContiguousFluidTiles(device, commandBuffer, arena, compactedBatch, 0U, true, batchBytes)) {
        arena.requiresFullRebuild = true;
        return false;
    }
    std::erase_if(arenaState.residentTiles, [&](const auto& entry) noexcept {
        return entry.second.fluidSlot.resident && entry.second.fluidSlot.passKind == passKind &&
               !survivedExistingKeys.contains(entry.first);
    });
    arena.vertexHighWaterCount = 0U;
    for (std::size_t index = 0U; index < compactedBatch.size(); ++index) {
        const auto& tile = compactedBatch[index];
        if (index < incomingTiles.size()) {
            recordFluidSubSlot(*tile, arena.vertexHighWaterCount, stagedSlotsOut[tile->key]);
        } else if (const auto residentIterator = arenaState.residentTiles.find(tile->key);
                   residentIterator != arenaState.residentTiles.end()) {
            recordFluidSubSlot(*tile, arena.vertexHighWaterCount, residentIterator->second.fluidSlot);
        }
    }
    arena.hasPendingFullRebuild = true;
    arena.hasPendingIncrementalUpload = arena.requiresFullRebuild = false;
    uploadedBytesInOut += batchBytes;
    return true;
}

} // namespace derivean::render::terrainTileManager::detail
