#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidStitchedIndices.hpp"
#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "archetype-fluid/schema/CompiledArchetypeFluidTile.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <span>

namespace derivean::render::archetypeFluid::detail {

[[nodiscard]] inline bool ensureStaticFluidStitchedIndexBufferInitialized(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TileFluidStaticIndexState& indexState) noexcept {
    if (indexState.initialized || indexState.pendingInitialization) {
        return true;
    }
    if (device == nullptr || commandBuffer == nullptr) {
        return false;
    }
    const StaticFluidStitchedIndexTable table = buildStaticFluidStitchedIndexTable();
    const auto byteCount = static_cast<std::uint32_t>(table.paddedIndices.size() * sizeof(std::uint16_t));
    if (byteCount == 0U) {
        return false;
    }
    if (indexState.indexBuffer == nullptr) {
        const SDL_GPUBufferCreateInfo indexDescription{
            SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, byteCount, 0U};
        indexState.indexBuffer = SDL_CreateGPUBuffer(device, &indexDescription);
        if (indexState.indexBuffer == nullptr) {
            return false;
        }
    }
    if (indexState.stagingTransferBuffer == nullptr) {
        const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, byteCount, 0U};
        indexState.stagingTransferBuffer = SDL_CreateGPUTransferBuffer(device, &transferDescription);
        if (indexState.stagingTransferBuffer == nullptr) {
            return false;
        }
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(device, indexState.stagingTransferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    std::memcpy(mappedMemory, table.paddedIndices.data(), byteCount);
    SDL_UnmapGPUTransferBuffer(device, indexState.stagingTransferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{indexState.stagingTransferBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{indexState.indexBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);

    indexState.variantRanges = table.variantRanges;
    indexState.totalPaddedIndexCount = static_cast<std::uint32_t>(table.paddedIndices.size());
    indexState.pendingInitialization = true;
    return true;
}

inline void releaseStaticFluidStitchedIndexBuffer(SDL_GPUDevice* device,
                                                  TileFluidStaticIndexState& indexState) noexcept {
    if (device != nullptr) {
        if (indexState.stagingTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, indexState.stagingTransferBuffer);
        }
        if (indexState.indexBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, indexState.indexBuffer);
        }
    }
    indexState = {};
}

[[nodiscard]] inline bool ensureFluidArenaVertexBuffer(SDL_GPUDevice* device, TileFluidGpuArenaState& arenaState,
                                                       std::uint32_t requiredVertices) noexcept {
    const std::uint32_t targetVertices =
        std::min(archetypeFluidMaximumVertexArenaCount,
                 std::bit_ceil(std::max(requiredVertices, archetypeFluidInitialVertexArenaCount)));
    if (requiredVertices > targetVertices) {
        return false;
    }

    if (arenaState.vertexStorageBuffer == nullptr || arenaState.vertexCapacityCount < requiredVertices) {
        const SDL_GPUBufferCreateInfo vertexDescription{
            SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            targetVertices * static_cast<std::uint32_t>(sizeof(ArchetypeFluidGpuVertex)),
            0U,
        };
        SDL_GPUBuffer* nextVertexBuffer = SDL_CreateGPUBuffer(device, &vertexDescription);
        if (nextVertexBuffer == nullptr) {
            return false;
        }
        if (arenaState.vertexStorageBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, arenaState.vertexStorageBuffer);
        }
        arenaState.vertexStorageBuffer = nextVertexBuffer;
        arenaState.vertexCapacityCount = targetVertices;
    }
    return true;
}

[[nodiscard]] inline bool ensureFluidUploadTransferBuffer(SDL_GPUDevice* device, TileFluidGpuArenaState& arenaState,
                                                          std::uint32_t requiredBytes) noexcept {
    if (arenaState.transferBuffer != nullptr && arenaState.transferCapacityBytes >= requiredBytes) {
        return true;
    }
    const std::uint32_t capacityBytes = std::bit_ceil(std::max<std::uint32_t>(requiredBytes, 65'536U));
    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capacityBytes, 0U};
    SDL_GPUTransferBuffer* nextTransfer = SDL_CreateGPUTransferBuffer(device, &transferDescription);
    if (nextTransfer == nullptr) {
        return false;
    }
    if (arenaState.transferBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, arenaState.transferBuffer);
    }
    arenaState.transferBuffer = nextTransfer;
    arenaState.transferCapacityBytes = capacityBytes;
    return true;
}

[[nodiscard]] inline bool uploadContiguousFluidTilePayloads(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TileFluidGpuArenaState& arenaState,
    std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> tiles, std::uint32_t destinationFirstVertex,
    bool cycleDestinationBuffers, std::size_t& uploadedBytesOut) noexcept {
    std::uint32_t totalVertices = 0U;
    for (const auto& tile : tiles) {
        totalVertices += static_cast<std::uint32_t>(tile->vertices.size());
    }
    const std::uint32_t vertexBytes = totalVertices * static_cast<std::uint32_t>(sizeof(ArchetypeFluidGpuVertex));
    if (vertexBytes == 0U || !ensureFluidUploadTransferBuffer(device, arenaState, vertexBytes)) {
        return false;
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device, arenaState.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* vertexWriteCursor = static_cast<ArchetypeFluidGpuVertex*>(mappedMemory);
    for (const auto& tile : tiles) {
        std::memcpy(vertexWriteCursor, tile->vertices.data(), tile->vertices.size() * sizeof(ArchetypeFluidGpuVertex));
        vertexWriteCursor += tile->vertices.size();
    }
    SDL_UnmapGPUTransferBuffer(device, arenaState.transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation vertexSource{arenaState.transferBuffer, 0U};
    const SDL_GPUBufferRegion vertexDestination{
        arenaState.vertexStorageBuffer,
        destinationFirstVertex * static_cast<std::uint32_t>(sizeof(ArchetypeFluidGpuVertex)),
        vertexBytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &vertexSource, &vertexDestination, cycleDestinationBuffers);
    SDL_EndGPUCopyPass(copyPass);

    uploadedBytesOut = static_cast<std::size_t>(vertexBytes);
    return true;
}

inline void recordUploadedFluidTileSlots(TileFluidGpuArenaState& arenaState,
                                         std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> tiles,
                                         std::uint64_t currentFrameNumber, std::uint32_t& vertexCursorInOut,
                                         bool trackPendingMutations) {
    for (const auto& tile : tiles) {
        const auto vertexCount = static_cast<std::uint32_t>(tile->vertices.size());
        const ArchetypeFluidBoundsKey boundsKey{tile->key.westMeters, tile->key.northMeters, tile->key.edgeMeters};
        if (trackPendingMutations) {
            std::optional<TileFluidGpuSlot> previousSlot;
            if (const auto previousIterator = arenaState.residentSlots.find(boundsKey);
                previousIterator != arenaState.residentSlots.end()) {
                previousSlot = previousIterator->second;
            }
            arenaState.pendingSlotMutations.push_back(PendingFluidGpuSlotMutation{
                .boundsKey = boundsKey,
                .previousSlot = previousSlot,
            });
        }
        arenaState.residentSlots.insert_or_assign(boundsKey, TileFluidGpuSlot{
                                                                 .boundsKey = boundsKey,
                                                                 .sourceMatterRevision = tile->key.sourceMatterRevision,
                                                                 .liveOverlayRevision = tile->key.liveOverlayRevision,
                                                                 .firstVertex = vertexCursorInOut,
                                                                 .vertexCount = vertexCount,
                                                                 .lastUsedFrame = currentFrameNumber,
                                                             });
        vertexCursorInOut += vertexCount;
    }
}

inline void rollbackPendingFluidSlotMutations(TileFluidGpuArenaState& arenaState) noexcept {
    for (auto iterator = arenaState.pendingSlotMutations.rbegin(); iterator != arenaState.pendingSlotMutations.rend();
         ++iterator) {
        if (iterator->previousSlot.has_value()) {
            arenaState.residentSlots.insert_or_assign(iterator->boundsKey, *iterator->previousSlot);
        } else {
            arenaState.residentSlots.erase(iterator->boundsKey);
        }
    }
    arenaState.vertexHighWaterCount = arenaState.previousVertexHighWaterCount;
}

} // namespace derivean::render::archetypeFluid::detail
