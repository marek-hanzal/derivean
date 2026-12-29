#include "terrain-tile-manager/fn/TerrainTileSolidGpuArenas.hpp"

#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/constant/TerrainTileManagerConstants.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuBufferTransfer.hpp"
#include "terrain-tile-manager/schema/CdlodTerrainGpuVertex.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::terrainTileManager::detail {

bool uploadOrCompactCdlodArena(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                               TerrainTileGpuArenaState& arenaState, std::span<const CompiledTilePointer> incomingTiles,
                               const TerrainTileBoundsSet& incomingBounds, const TerrainTileBoundsSet& hotBounds,
                               std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::CdlodSolidSlot,
                                                  TerrainTileBoundsKeyHash>& stagedSlotsOut,
                               std::size_t& uploadedBytesInOut) {
    auto& arena = arenaState.cdlodArena;
    if (incomingTiles.empty() && !arena.requiresFullRebuild) {
        return true;
    }
    const auto accessCdlodVertices = [](const CompiledTerrainTile& tile) noexcept {
        return std::span<const CdlodTerrainGpuVertex>{tile.cdlodSolidVertices};
    };
    std::uint64_t incomingVertices = 0U;
    for (const auto& tile : incomingTiles) {
        incomingVertices += tile->cdlodSolidVertices.size();
    }
    const std::size_t existingCdlodCount =
        countResidentArenaTiles(arenaState, [](const TerrainTileGpuSlot& slot) noexcept {
            return slot.cdlodSolidSlot.resident;
        });
    const bool mustCompact =
        arena.vertexStorageBuffer == nullptr || arena.requiresFullRebuild ||
        static_cast<std::uint64_t>(arena.vertexHighWaterCount) + incomingVertices > arena.vertexCapacityCount ||
        existingCdlodCount + incomingTiles.size() > cdlodSolidMaximumResidentTiles;

    if (!mustCompact) {
        arena.previousVertexHighWaterCount = arena.vertexHighWaterCount;
        std::size_t batchBytes = 0U;
        if (!uploadContiguousVertexOnlyTiles<CdlodTerrainGpuVertex>(device, commandBuffer, arena, incomingTiles,
                                                                    arena.vertexHighWaterCount, false,
                                                                    accessCdlodVertices, batchBytes)) {
            return false;
        }
        for (const auto& tile : incomingTiles) {
            recordCdlodSubSlot(*tile, arena.vertexHighWaterCount, stagedSlotsOut[tile->boundsKey]);
        }
        arena.hasPendingIncrementalUpload = true;
        uploadedBytesInOut += batchBytes;
        return true;
    }

    std::vector<CompiledTilePointer> compactedBatch(incomingTiles.begin(), incomingTiles.end());
    const auto retainedLimitVertices = static_cast<std::uint64_t>(static_cast<double>(cdlodSolidMaximumVertexCapacity) *
                                                                  arenaCompactionRetainedCapacityFraction);
    std::uint64_t totalVertices = incomingVertices;
    TerrainTileBoundsSet survivedExistingBounds;
    for (const auto& existingTile : collectPrioritizedExistingArenaTiles(arenaState, incomingBounds, hotBounds,
                                                                         [](const TerrainTileGpuSlot& slot) noexcept {
                                                                             return slot.cdlodSolidSlot.resident;
                                                                         })) {
        const std::uint64_t nextVertices = totalVertices + existingTile->cdlodSolidVertices.size();
        if (nextVertices > retainedLimitVertices || compactedBatch.size() >= cdlodSolidMaximumResidentTiles) {
            continue;
        }
        totalVertices = nextVertices;
        survivedExistingBounds.insert(existingTile->boundsKey);
        compactedBatch.push_back(existingTile);
    }
    if (compactedBatch.empty()) {
        arena.vertexHighWaterCount = 0U;
        arena.requiresFullRebuild = false;
        return true;
    }
    if (!ensureGrowOnlyGpuBuffer(device, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                                 static_cast<std::uint32_t>(sizeof(CdlodTerrainGpuVertex)),
                                 static_cast<std::uint32_t>(totalVertices), cdlodSolidInitialVertexCapacity,
                                 cdlodSolidMaximumVertexCapacity, arena.vertexStorageBuffer,
                                 arena.vertexCapacityCount)) {
        arena.requiresFullRebuild = true;
        return false;
    }
    std::size_t batchBytes = 0U;
    if (!uploadContiguousVertexOnlyTiles<CdlodTerrainGpuVertex>(device, commandBuffer, arena, compactedBatch, 0U, true,
                                                                accessCdlodVertices, batchBytes)) {
        arena.requiresFullRebuild = true;
        return false;
    }
    finalizeCompactedVertexOnlyArenaState(
        arenaState, arena, compactedBatch, incomingTiles.size(), batchBytes,
        [&](const auto& entry) noexcept {
            return entry.second.cdlodSolidSlot.resident && !incomingBounds.contains(entry.first) &&
                   !survivedExistingBounds.contains(entry.first);
        },
        [&](const CompiledTerrainTile& tile, std::uint32_t& cursor) noexcept {
            recordCdlodSubSlot(tile, cursor, stagedSlotsOut[tile.boundsKey]);
        },
        [&](const CompiledTerrainTile& tile, std::uint32_t& cursor, TerrainTileGpuSlot& residentSlot) noexcept {
            recordCdlodSubSlot(tile, cursor, residentSlot.cdlodSolidSlot);
        },
        uploadedBytesInOut);
    return true;
}

bool uploadOrCompactVolumetricArena(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                    TerrainTileGpuArenaState& arenaState,
                                    std::span<const CompiledTilePointer> incomingTiles,
                                    const TerrainTileBoundsSet& incomingBounds, const TerrainTileBoundsSet& hotBounds,
                                    std::unordered_map<TerrainTileBoundsKey, TerrainTileGpuSlot::VolumetricSolidSlot,
                                                       TerrainTileBoundsKeyHash>& stagedSlotsOut,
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
    const std::size_t existingVolumetricCount =
        countResidentArenaTiles(arenaState, [](const TerrainTileGpuSlot& slot) noexcept {
            return slot.volumetricSolidSlot.resident;
        });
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
                                    stagedSlotsOut[tile->boundsKey]);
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
    TerrainTileBoundsSet survivedExistingBounds;
    for (const auto& existingTile : collectPrioritizedExistingArenaTiles(arenaState, incomingBounds, hotBounds,
                                                                         [](const TerrainTileGpuSlot& slot) noexcept {
                                                                             return slot.volumetricSolidSlot.resident;
                                                                         })) {
        const std::uint64_t nextVertices = totalVertices + existingTile->volumetricSolidVertices.size();
        const std::uint64_t nextIndices = totalIndices + existingTile->volumetricSolidPaddedIndices.size();
        if (nextVertices > retainedLimitVertices || nextIndices > retainedLimitIndices ||
            compactedBatch.size() >= volumetricSolidMaximumResidentTiles) {
            continue;
        }
        totalVertices = nextVertices;
        totalIndices = nextIndices;
        survivedExistingBounds.insert(existingTile->boundsKey);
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
        return entry.second.volumetricSolidSlot.resident && !incomingBounds.contains(entry.first) &&
               !survivedExistingBounds.contains(entry.first);
    });
    std::erase_if(arenaState.residentTilePayloads, [&](const auto& entry) noexcept {
        return !arenaState.residentTiles.contains(entry.first);
    });
    arena.vertexHighWaterCount = arena.indexHighWaterCount = 0U;
    for (std::size_t index = 0U; index < compactedBatch.size(); ++index) {
        const auto& tile = compactedBatch[index];
        if (index < incomingTiles.size()) {
            recordVolumetricSubSlot(*tile, arena.vertexHighWaterCount, arena.indexHighWaterCount,
                                    stagedSlotsOut[tile->boundsKey]);
        } else if (const auto residentIterator = arenaState.residentTiles.find(tile->boundsKey);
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

} // namespace derivean::render::terrainTileManager::detail
