#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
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

[[nodiscard]] constexpr std::uint32_t alignUpToSixteenBytes(std::uint32_t byteCount) noexcept {
    return (byteCount + 15U) & ~15U;
}

[[nodiscard]] inline bool ensureFluidArenaBuffers(SDL_GPUDevice* device, TileFluidGpuArenaState& arenaState,
                                                  std::uint32_t requiredVertices,
                                                  std::uint32_t requiredIndices) noexcept {
    const std::uint32_t targetVertices = std::min(
        archetypeFluidMaximumVertexArenaCount,
        std::bit_ceil(std::max(requiredVertices, archetypeFluidInitialVertexArenaCount)));
    const std::uint32_t targetIndices = std::min(
        archetypeFluidMaximumIndexArenaCount,
        std::bit_ceil(std::max(requiredIndices, archetypeFluidInitialIndexArenaCount)));
    if (requiredVertices > targetVertices || requiredIndices > targetIndices) {
        return false;
    }

    if (arenaState.vertexStorageBuffer == nullptr || arenaState.vertexCapacityCount < requiredVertices) {
        const SDL_GPUBufferCreateInfo vertexDescription{
            SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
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

    if (arenaState.indexBuffer == nullptr || arenaState.indexCapacityCount < requiredIndices) {
        const SDL_GPUBufferCreateInfo indexDescription{
            SDL_GPU_BUFFERUSAGE_INDEX,
            targetIndices * static_cast<std::uint32_t>(sizeof(std::uint16_t)),
            0U,
        };
        SDL_GPUBuffer* nextIndexBuffer = SDL_CreateGPUBuffer(device, &indexDescription);
        if (nextIndexBuffer == nullptr) {
            return false;
        }
        if (arenaState.indexBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(device, arenaState.indexBuffer);
        }
        arenaState.indexBuffer = nextIndexBuffer;
        arenaState.indexCapacityCount = targetIndices;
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
    std::uint32_t destinationFirstIndex, bool cycleDestinationBuffers, std::size_t& uploadedBytesOut) noexcept {
    std::uint32_t totalVertices = 0U;
    std::uint32_t totalPaddedIndices = 0U;
    for (const auto& tile : tiles) {
        totalVertices += static_cast<std::uint32_t>(tile->vertices.size());
        totalPaddedIndices += static_cast<std::uint32_t>(tile->paddedIndices.size());
    }
    const std::uint32_t vertexBytes = totalVertices * static_cast<std::uint32_t>(sizeof(ArchetypeFluidGpuVertex));
    const std::uint32_t indexBytes = totalPaddedIndices * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    const std::uint32_t indexStagingOffsetBytes = alignUpToSixteenBytes(vertexBytes);
    const std::uint32_t totalStagingBytes = indexStagingOffsetBytes + indexBytes;
    if (vertexBytes == 0U || indexBytes == 0U ||
        !ensureFluidUploadTransferBuffer(device, arenaState, totalStagingBytes)) {
        return false;
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device, arenaState.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* baseBytes = static_cast<std::uint8_t*>(mappedMemory);
    auto* vertexWriteCursor = reinterpret_cast<ArchetypeFluidGpuVertex*>(baseBytes);
    auto* indexWriteCursor = reinterpret_cast<std::uint16_t*>(baseBytes + indexStagingOffsetBytes);
    for (const auto& tile : tiles) {
        std::memcpy(vertexWriteCursor, tile->vertices.data(), tile->vertices.size() * sizeof(ArchetypeFluidGpuVertex));
        vertexWriteCursor += tile->vertices.size();
        std::memcpy(indexWriteCursor, tile->paddedIndices.data(), tile->paddedIndices.size() * sizeof(std::uint16_t));
        indexWriteCursor += tile->paddedIndices.size();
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

    const SDL_GPUTransferBufferLocation indexSource{arenaState.transferBuffer, indexStagingOffsetBytes};
    const SDL_GPUBufferRegion indexDestination{
        arenaState.indexBuffer,
        destinationFirstIndex * static_cast<std::uint32_t>(sizeof(std::uint16_t)),
        indexBytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &indexSource, &indexDestination, cycleDestinationBuffers);
    SDL_EndGPUCopyPass(copyPass);

    uploadedBytesOut = static_cast<std::size_t>(vertexBytes) + static_cast<std::size_t>(indexBytes);
    return true;
}

inline void recordUploadedFluidTileSlots(TileFluidGpuArenaState& arenaState,
                                         std::span<const std::shared_ptr<const CompiledArchetypeFluidTile>> tiles,
                                         std::uint64_t currentFrameNumber, std::uint32_t& vertexCursorInOut,
                                         std::uint32_t& indexCursorInOut, bool trackPendingAppends) {
    for (const auto& tile : tiles) {
        const auto vertexCount = static_cast<std::uint32_t>(tile->vertices.size());
        const auto paddedIndexCount = static_cast<std::uint32_t>(tile->paddedIndices.size());
        arenaState.residentSlots.insert_or_assign(tile->key, TileFluidGpuSlot{
                                                                 .key = tile->key,
                                                                 .firstVertex = vertexCursorInOut,
                                                                 .vertexCount = vertexCount,
                                                                 .firstIndex = indexCursorInOut,
                                                                 .indexCount = tile->triangleIndexCount,
                                                                 .paddedIndexCount = paddedIndexCount,
                                                                 .lastUsedFrame = currentFrameNumber,
                                                             });
        if (trackPendingAppends) {
            arenaState.pendingAppendedKeys.push_back(tile->key);
        }
        vertexCursorInOut += vertexCount;
        indexCursorInOut += paddedIndexCount;
    }
}

} // namespace derivean::render::archetypeFluid::detail
