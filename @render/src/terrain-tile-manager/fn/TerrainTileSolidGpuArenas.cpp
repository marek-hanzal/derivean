#include "terrain-tile-manager/fn/TerrainTileSolidGpuArenas.hpp"

#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuBufferTransfer.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuCompaction.hpp"
#include "terrain-tile-manager/fn/TerrainTileMeshletBufferTransfer.hpp"
#include "three-band-terrain/schema/BreaklineMeshletGpuVertex.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

bool uploadOrCompactVolumetricArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    std::span<const CompiledTilePointer> incomingTiles, const TerrainTileCpuCacheMap& tileCache,
    const TerrainTileKeySet& hotTileKeys,
    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot::VolumetricSolidSlot, TerrainTileKeyHash>& stagedSlotsOut,
    std::size_t& uploadedBytesInOut) {
    auto& arena = arenaState.volumetricArena;
    if (incomingTiles.empty() && !arena.requiresFullRebuild) {
        return true;
    }
    std::uint64_t incomingVertices = 0U;
    std::uint64_t incomingIndices = 0U;
    for (const auto& tile : incomingTiles) {
        incomingVertices += tile->volumetricSolidVertices.size();
        incomingIndices += tile->volumetricSolidPaddedIndices.size();
    }
    const std::size_t existingVolumetricCount = countResidentArenaTiles(
        arenaState, [](const TerrainTileGpuSlot& slot) noexcept { return slot.volumetricSolidSlot.resident; });
    const bool mustCompact =
        arena.vertexStorageBuffer == nullptr || arena.indexBuffer == nullptr || arena.requiresFullRebuild ||
        static_cast<std::uint64_t>(arena.vertexHighWaterCount) + incomingVertices > arena.vertexCapacityCount ||
        static_cast<std::uint64_t>(arena.indexHighWaterCount) + incomingIndices > arena.indexCapacityCount ||
        existingVolumetricCount + incomingTiles.size() > volumetricSolidMaximumResidentTiles;

    if (!mustCompact) {
        arena.previousVertexHighWaterCount = arena.vertexHighWaterCount;
        arena.previousIndexHighWaterCount = arena.indexHighWaterCount;
        std::size_t batchBytes = 0U;
        if (!uploadContiguousVolumetricTiles(device, commandBuffer, arena, incomingTiles, arena.vertexHighWaterCount,
                                             arena.indexHighWaterCount, false, batchBytes)) {
            return false;
        }
        for (const auto& tile : incomingTiles) {
            recordVolumetricSubSlot(*tile, arena.vertexHighWaterCount, arena.indexHighWaterCount,
                                    stagedSlotsOut[tile->key]);
        }
        arena.hasPendingIncrementalUpload = true;
        uploadedBytesInOut += batchBytes;
        return true;
    }

    std::vector<CompiledTilePointer> compactedBatch(incomingTiles.begin(), incomingTiles.end());
    const auto retainedLimitVertices = static_cast<std::uint64_t>(
        static_cast<double>(volumetricSolidMaximumVertexCapacity) * arenaCompactionRetainedCapacityFraction);
    const auto retainedLimitIndices = static_cast<std::uint64_t>(
        static_cast<double>(volumetricSolidMaximumIndexCapacity) * arenaCompactionRetainedCapacityFraction);
    std::uint64_t totalVertices = incomingVertices;
    std::uint64_t totalIndices = incomingIndices;
    TerrainTileKeySet survivedExistingKeys;
    for (const auto& existingTile : collectPrioritizedExistingArenaTiles(
             arenaState, tileCache, hotTileKeys,
             [](const TerrainTileGpuSlot& slot) noexcept { return slot.volumetricSolidSlot.resident; })) {
        const std::uint64_t nextVertices = totalVertices + existingTile->volumetricSolidVertices.size();
        const std::uint64_t nextIndices = totalIndices + existingTile->volumetricSolidPaddedIndices.size();
        if (nextVertices > retainedLimitVertices || nextIndices > retainedLimitIndices ||
            compactedBatch.size() >= volumetricSolidMaximumResidentTiles) {
            continue;
        }
        totalVertices = nextVertices;
        totalIndices = nextIndices;
        survivedExistingKeys.insert(existingTile->key);
        compactedBatch.push_back(existingTile);
    }
    if (compactedBatch.empty()) {
        arena.vertexHighWaterCount = arena.indexHighWaterCount = 0U;
        arena.requiresFullRebuild = false;
        return true;
    }
    if (!ensureGrowOnlyGpuBuffer(device, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                 static_cast<std::uint32_t>(sizeof(world::VolumetricTerrainGpuVertex)),
                                 static_cast<std::uint32_t>(totalVertices), volumetricSolidInitialVertexCapacity,
                                 volumetricSolidMaximumVertexCapacity, arena.vertexStorageBuffer,
                                 arena.vertexCapacityCount) ||
        !ensureGrowOnlyGpuBuffer(device, SDL_GPU_BUFFERUSAGE_INDEX, static_cast<std::uint32_t>(sizeof(std::uint16_t)),
                                 static_cast<std::uint32_t>(totalIndices), volumetricSolidInitialIndexCapacity,
                                 volumetricSolidMaximumIndexCapacity, arena.indexBuffer, arena.indexCapacityCount)) {
        arena.requiresFullRebuild = true;
        return false;
    }
    std::size_t batchBytes = 0U;
    if (!uploadContiguousVolumetricTiles(device, commandBuffer, arena, compactedBatch, 0U, 0U, true, batchBytes)) {
        arena.requiresFullRebuild = true;
        return false;
    }
    std::erase_if(arenaState.residentTiles, [&](const auto& entry) noexcept {
        return entry.second.volumetricSolidSlot.resident && !survivedExistingKeys.contains(entry.first);
    });
    arena.vertexHighWaterCount = arena.indexHighWaterCount = 0U;
    for (std::size_t index = 0U; index < compactedBatch.size(); ++index) {
        const auto& tile = compactedBatch[index];
        if (index < incomingTiles.size()) {
            recordVolumetricSubSlot(*tile, arena.vertexHighWaterCount, arena.indexHighWaterCount,
                                    stagedSlotsOut[tile->key]);
        } else if (const auto residentIterator = arenaState.residentTiles.find(tile->key);
                   residentIterator != arenaState.residentTiles.end()) {
            recordVolumetricSubSlot(*tile, arena.vertexHighWaterCount, arena.indexHighWaterCount,
                                    residentIterator->second.volumetricSolidSlot);
        }
    }
    arena.hasPendingFullRebuild = true;
    arena.hasPendingIncrementalUpload = arena.requiresFullRebuild = false;
    uploadedBytesInOut += batchBytes;
    return true;
}

bool uploadOrCompactMeshletArena(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState& arenaState,
    std::span<const CompiledTilePointer> incomingTiles, const TerrainTileCpuCacheMap& tileCache,
    const TerrainTileKeySet& hotTileKeys,
    std::unordered_map<TerrainTileKey, TerrainTileGpuSlot::MeshletSolidSlot, TerrainTileKeyHash>& stagedSlotsOut,
    std::size_t& uploadedBytesInOut) {
    auto& arena = arenaState.meshletArena;
    if (incomingTiles.empty() && !arena.requiresFullRebuild) {
        return true;
    }
    std::uint64_t incomingVertices = 0U, incomingIndices = 0U, incomingShellBlocks = 0U;
    for (const auto& tile : incomingTiles) {
        incomingVertices += tile->meshletSolidVertices.size();
        incomingIndices += tile->meshletSolidPaddedIndices.size();
        incomingShellBlocks += tile->hasActiveShellBlock ? 1U : 0U;
    }
    const std::size_t existingMeshletCount = countResidentArenaTiles(
        arenaState, [](const TerrainTileGpuSlot& slot) noexcept { return slot.meshletSolidSlot.resident; });
    const bool mustCompact =
        arena.vertexStorageBuffer == nullptr || arena.indexBuffer == nullptr ||
        arena.shellBlocksStorageBuffer == nullptr || arena.requiresFullRebuild || arena.shellBlockHighWaterCount == 0U ||
        static_cast<std::uint64_t>(arena.vertexHighWaterCount) + incomingVertices > arena.vertexCapacityCount ||
        static_cast<std::uint64_t>(arena.indexHighWaterCount) + incomingIndices > arena.indexCapacityCount ||
        static_cast<std::uint64_t>(arena.shellBlockHighWaterCount) + incomingShellBlocks >
            arena.shellBlockCapacityCount ||
        existingMeshletCount + incomingTiles.size() > meshletSolidMaximumResidentTiles;

    if (!mustCompact) {
        arena.previousVertexHighWaterCount = arena.vertexHighWaterCount;
        arena.previousIndexHighWaterCount = arena.indexHighWaterCount;
        arena.previousShellBlockHighWaterCount = arena.shellBlockHighWaterCount;
        std::size_t batchBytes = 0U;
        if (!uploadContiguousMeshletTiles(device, commandBuffer, arena, incomingTiles, arena.vertexHighWaterCount,
                                          arena.indexHighWaterCount, arena.shellBlockHighWaterCount, false, false,
                                          batchBytes)) {
            return false;
        }
        for (const auto& tile : incomingTiles) {
            recordMeshletSubSlot(*tile, arena.vertexHighWaterCount, arena.indexHighWaterCount,
                                 arena.shellBlockHighWaterCount, stagedSlotsOut[tile->key]);
        }
        arena.hasPendingIncrementalUpload = true;
        uploadedBytesInOut += batchBytes;
        return true;
    }

    std::vector<CompiledTilePointer> compactedBatch(incomingTiles.begin(), incomingTiles.end());
    const auto retainedLimitVertices = static_cast<std::uint64_t>(
        static_cast<double>(meshletSolidMaximumVertexCapacity) * arenaCompactionRetainedCapacityFraction);
    const auto retainedLimitIndices = static_cast<std::uint64_t>(
        static_cast<double>(meshletSolidMaximumIndexCapacity) * arenaCompactionRetainedCapacityFraction);
    const auto retainedLimitShells = static_cast<std::uint64_t>(
        static_cast<double>(meshletSolidMaximumShellBlockCapacity) * arenaCompactionRetainedCapacityFraction);
    std::uint64_t totalVertices = incomingVertices, totalIndices = incomingIndices, totalShells = 1U + incomingShellBlocks;
    TerrainTileKeySet survivedExistingKeys;
    for (const auto& existingTile : collectPrioritizedExistingArenaTiles(
             arenaState, tileCache, hotTileKeys,
             [](const TerrainTileGpuSlot& slot) noexcept { return slot.meshletSolidSlot.resident; })) {
        const std::uint64_t nextVertices = totalVertices + existingTile->meshletSolidVertices.size();
        const std::uint64_t nextIndices = totalIndices + existingTile->meshletSolidPaddedIndices.size();
        const std::uint64_t nextShells = totalShells + (existingTile->hasActiveShellBlock ? 1U : 0U);
        if (nextVertices > retainedLimitVertices || nextIndices > retainedLimitIndices ||
            nextShells > retainedLimitShells || compactedBatch.size() >= meshletSolidMaximumResidentTiles) {
            continue;
        }
        totalVertices = nextVertices;
        totalIndices = nextIndices;
        totalShells = nextShells;
        survivedExistingKeys.insert(existingTile->key);
        compactedBatch.push_back(existingTile);
    }
    if (compactedBatch.empty()) {
        arena.vertexHighWaterCount = arena.indexHighWaterCount = arena.shellBlockHighWaterCount = 0U;
        arena.requiresFullRebuild = false;
        return true;
    }
    if (!ensureGrowOnlyGpuBuffer(device, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                 static_cast<std::uint32_t>(sizeof(world::BreaklineMeshletGpuVertex)),
                                 static_cast<std::uint32_t>(totalVertices), meshletSolidInitialVertexCapacity,
                                 meshletSolidMaximumVertexCapacity, arena.vertexStorageBuffer,
                                 arena.vertexCapacityCount) ||
        !ensureGrowOnlyGpuBuffer(device, SDL_GPU_BUFFERUSAGE_INDEX, static_cast<std::uint32_t>(sizeof(std::uint16_t)),
                                 static_cast<std::uint32_t>(totalIndices), meshletSolidInitialIndexCapacity,
                                 meshletSolidMaximumIndexCapacity, arena.indexBuffer, arena.indexCapacityCount) ||
        !ensureGrowOnlyGpuBuffer(
            device, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            static_cast<std::uint32_t>(sizeof(engine::breaklineMeshlets::CompiledStratigraphicShellBlock)),
            static_cast<std::uint32_t>(totalShells), meshletSolidInitialShellBlockCapacity,
            meshletSolidMaximumShellBlockCapacity, arena.shellBlocksStorageBuffer, arena.shellBlockCapacityCount)) {
        arena.requiresFullRebuild = true;
        return false;
    }
    std::size_t batchBytes = 0U;
    if (!uploadContiguousMeshletTiles(device, commandBuffer, arena, compactedBatch, 0U, 0U, 0U, true, true,
                                      batchBytes)) {
        arena.requiresFullRebuild = true;
        return false;
    }
    std::erase_if(arenaState.residentTiles, [&](const auto& entry) noexcept {
        return entry.second.meshletSolidSlot.resident && !survivedExistingKeys.contains(entry.first);
    });
    arena.vertexHighWaterCount = arena.indexHighWaterCount = 0U;
    arena.shellBlockHighWaterCount = 1U;
    for (std::size_t index = 0U; index < compactedBatch.size(); ++index) {
        const auto& tile = compactedBatch[index];
        if (index < incomingTiles.size()) {
            recordMeshletSubSlot(*tile, arena.vertexHighWaterCount, arena.indexHighWaterCount,
                                 arena.shellBlockHighWaterCount, stagedSlotsOut[tile->key]);
        } else if (const auto residentIterator = arenaState.residentTiles.find(tile->key);
                   residentIterator != arenaState.residentTiles.end()) {
            recordMeshletSubSlot(*tile, arena.vertexHighWaterCount, arena.indexHighWaterCount,
                                 arena.shellBlockHighWaterCount, residentIterator->second.meshletSolidSlot);
        }
    }
    arena.hasPendingFullRebuild = true;
    arena.hasPendingIncrementalUpload = arena.requiresFullRebuild = false;
    uploadedBytesInOut += batchBytes;
    return true;
}

} // namespace derivean::render::terrainTileManager::detail
