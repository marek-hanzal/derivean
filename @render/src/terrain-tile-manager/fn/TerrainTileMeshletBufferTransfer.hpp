#pragma once

#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuBufferTransfer.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"
#include "three-band-terrain/schema/BreaklineMeshletGpuVertex.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <span>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] inline bool uploadContiguousMeshletTiles(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
    TerrainTileGpuArenaState::MeshletSolidArena& meshletArena,
    std::span<const std::shared_ptr<const CompiledTerrainTile>> tiles, std::uint32_t destinationFirstVertex,
    std::uint32_t destinationFirstIndex, std::uint32_t destinationFirstShellBlock, bool includePlaceholderShellZero,
    bool cycleDestinationBuffers, std::size_t& uploadedBytesOut) noexcept {
    uploadedBytesOut = 0U;
    std::uint32_t totalVertices = 0U;
    std::uint32_t totalPaddedIndices = 0U;
    std::uint32_t totalShellBlocks = includePlaceholderShellZero ? 1U : 0U;
    for (const auto& tile : tiles) {
        totalVertices += static_cast<std::uint32_t>(tile->meshletSolidVertices.size());
        totalPaddedIndices += static_cast<std::uint32_t>(tile->meshletSolidPaddedIndices.size());
        if (tile->hasActiveShellBlock) {
            ++totalShellBlocks;
        }
    }
    const std::uint32_t vertexBytes =
        totalVertices * static_cast<std::uint32_t>(sizeof(world::BreaklineMeshletGpuVertex));
    const std::uint32_t indexBytes = totalPaddedIndices * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    const std::uint32_t shellBytes =
        totalShellBlocks * static_cast<std::uint32_t>(sizeof(engine::breaklineMeshlets::CompiledStratigraphicShellBlock));
    if (vertexBytes == 0U || indexBytes == 0U) {
        return true;
    }
    const std::uint32_t indexStagingOffsetBytes = alignUpToSixteenBytes(vertexBytes);
    const std::uint32_t shellStagingOffsetBytes = alignUpToSixteenBytes(indexStagingOffsetBytes + indexBytes);
    const std::uint32_t totalStagingBytes = shellStagingOffsetBytes + shellBytes;
    if (!ensureUploadTransferBuffer(device, meshletArena.transferBuffer, meshletArena.transferCapacityBytes,
                                    totalStagingBytes)) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(device, meshletArena.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* baseBytes = static_cast<std::uint8_t*>(mappedMemory);
    auto* vertexCursor = reinterpret_cast<world::BreaklineMeshletGpuVertex*>(baseBytes);
    auto* indexCursor = reinterpret_cast<std::uint16_t*>(baseBytes + indexStagingOffsetBytes);
    auto* shellCursor =
        reinterpret_cast<engine::breaklineMeshlets::CompiledStratigraphicShellBlock*>(baseBytes + shellStagingOffsetBytes);
    if (includePlaceholderShellZero) {
        const engine::breaklineMeshlets::CompiledStratigraphicShellBlock placeholderShell{};
        std::memcpy(shellCursor, &placeholderShell, sizeof(placeholderShell));
        ++shellCursor;
    }
    for (const auto& tile : tiles) {
        std::memcpy(vertexCursor, tile->meshletSolidVertices.data(),
                    tile->meshletSolidVertices.size() * sizeof(world::BreaklineMeshletGpuVertex));
        vertexCursor += tile->meshletSolidVertices.size();
        std::memcpy(indexCursor, tile->meshletSolidPaddedIndices.data(),
                    tile->meshletSolidPaddedIndices.size() * sizeof(std::uint16_t));
        indexCursor += tile->meshletSolidPaddedIndices.size();
        if (tile->hasActiveShellBlock) {
            std::memcpy(shellCursor, &tile->stratigraphicShellBlock, sizeof(tile->stratigraphicShellBlock));
            ++shellCursor;
        }
    }
    SDL_UnmapGPUTransferBuffer(device, meshletArena.transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation vertexSource{meshletArena.transferBuffer, 0U};
    const SDL_GPUBufferRegion vertexDestination{
        meshletArena.vertexStorageBuffer,
        destinationFirstVertex * static_cast<std::uint32_t>(sizeof(world::BreaklineMeshletGpuVertex)),
        vertexBytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &vertexSource, &vertexDestination, cycleDestinationBuffers);

    const SDL_GPUTransferBufferLocation indexSource{meshletArena.transferBuffer, indexStagingOffsetBytes};
    const SDL_GPUBufferRegion indexDestination{
        meshletArena.indexBuffer,
        destinationFirstIndex * static_cast<std::uint32_t>(sizeof(std::uint16_t)),
        indexBytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &indexSource, &indexDestination, cycleDestinationBuffers);

    if (shellBytes > 0U) {
        const SDL_GPUTransferBufferLocation shellSource{meshletArena.transferBuffer, shellStagingOffsetBytes};
        const SDL_GPUBufferRegion shellDestination{
            meshletArena.shellBlocksStorageBuffer,
            destinationFirstShellBlock *
                static_cast<std::uint32_t>(sizeof(engine::breaklineMeshlets::CompiledStratigraphicShellBlock)),
            shellBytes,
        };
        SDL_UploadToGPUBuffer(copyPass, &shellSource, &shellDestination, cycleDestinationBuffers);
    }
    SDL_EndGPUCopyPass(copyPass);

    uploadedBytesOut =
        static_cast<std::size_t>(vertexBytes) + static_cast<std::size_t>(indexBytes) + static_cast<std::size_t>(shellBytes);
    return true;
}

} // namespace derivean::render::terrainTileManager::detail
