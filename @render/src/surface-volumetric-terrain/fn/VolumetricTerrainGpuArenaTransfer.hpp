#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainRenderConstants.hpp"
#include "surface-volumetric-terrain/fn/PackVolumetricTerrainGpuVertices.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainBrickCulling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuArenaState.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/vec3.hpp>
#include <span>
#include <vector>

namespace derivean::render::world::detail {

struct PackedVolumetricBrickPayload {
    engine::surfaceVolumetricTerrain::VolumetricTerrainBrickKey key{};
    std::vector<VolumetricTerrainGpuVertex> vertices;
    std::vector<std::uint16_t> paddedIndices;
    std::uint32_t triangleIndexCount = 0U;
    glm::vec3 minimumCurvedMeters{0.0f};
    glm::vec3 maximumCurvedMeters{0.0f};
    std::uint64_t lastUsedFrame = 0U;
    bool staleContent = false;
};

[[nodiscard]] inline std::uint32_t alignUpToSixteenBytes(std::uint32_t byteCount) noexcept {
    return (byteCount + 15U) & ~15U;
}

[[nodiscard]] inline bool ensureVolumetricGpuStorageAndIndexBuffers(SDL_GPUDevice* device,
                                                                    VolumetricTerrainGpuArenaState& arenaState,
                                                                    std::uint32_t requiredVertices,
                                                                    std::uint32_t requiredIndices) {
    const std::uint32_t targetVertices =
        std::min(volumetricMaximumVertexArenaCount,
                 std::bit_ceil(std::max(requiredVertices, volumetricInitialVertexArenaCount)));
    const std::uint32_t targetIndices = std::min(
        volumetricMaximumIndexArenaCount, std::bit_ceil(std::max(requiredIndices, volumetricInitialIndexArenaCount)));
    if (requiredVertices > targetVertices || requiredIndices > targetIndices) {
        return false;
    }

    if (arenaState.vertexStorageBuffer == nullptr || arenaState.vertexCapacityCount < requiredVertices) {
        const SDL_GPUBufferCreateInfo vertexInformation{
            SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
            targetVertices * static_cast<std::uint32_t>(sizeof(VolumetricTerrainGpuVertex)),
            0U,
        };
        SDL_GPUBuffer* nextVertexBuffer = SDL_CreateGPUBuffer(device, &vertexInformation);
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
        const SDL_GPUBufferCreateInfo indexInformation{
            SDL_GPU_BUFFERUSAGE_INDEX,
            targetIndices * static_cast<std::uint32_t>(sizeof(std::uint16_t)),
            0U,
        };
        SDL_GPUBuffer* nextIndexBuffer = SDL_CreateGPUBuffer(device, &indexInformation);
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

[[nodiscard]] inline bool ensureVolumetricUploadTransferBuffer(SDL_GPUDevice* device,
                                                               VolumetricTerrainGpuArenaState& arenaState,
                                                               std::uint32_t requiredBytes) {
    if (arenaState.transferBuffer != nullptr && arenaState.transferCapacityBytes >= requiredBytes) {
        return true;
    }
    const std::uint32_t capacityBytes = std::bit_ceil(std::max<std::uint32_t>(requiredBytes, 65'536U));
    const SDL_GPUTransferBufferCreateInfo transferInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capacityBytes, 0U};
    SDL_GPUTransferBuffer* nextTransfer = SDL_CreateGPUTransferBuffer(device, &transferInformation);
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

[[nodiscard]] inline bool buildPackedVolumetricBrickPayload(
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh& mesh, double planetRadiusMeters,
    std::uint64_t lastUsedFrame, PackedVolumetricBrickPayload& payloadOut, bool staleContent = false) {
    if (!packVolumetricTerrainBrickMesh(mesh, payloadOut.vertices, payloadOut.paddedIndices,
                                        payloadOut.triangleIndexCount)) {
        return false;
    }
    payloadOut.key = mesh.key;
    payloadOut.lastUsedFrame = lastUsedFrame;
    payloadOut.staleContent = staleContent;
    computeVolumetricBrickCurvedBounds(mesh.key, mesh.minimumElevationMeters, mesh.maximumElevationMeters,
                                       planetRadiusMeters, payloadOut.minimumCurvedMeters,
                                       payloadOut.maximumCurvedMeters);
    return true;
}

[[nodiscard]] inline bool uploadContiguousVolumetricBrickPayloads(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, VolumetricTerrainGpuArenaState& arenaState,
    std::span<const PackedVolumetricBrickPayload> payloads, std::uint32_t destinationFirstVertex,
    std::uint32_t destinationFirstIndex, bool cycleDestinationBuffers, std::size_t& uploadedBytesOut) {
    std::uint32_t totalVertices = 0U;
    std::uint32_t totalPaddedIndices = 0U;
    for (const PackedVolumetricBrickPayload& payload : payloads) {
        totalVertices += static_cast<std::uint32_t>(payload.vertices.size());
        totalPaddedIndices += static_cast<std::uint32_t>(payload.paddedIndices.size());
    }
    const std::uint32_t vertexBytes = totalVertices * static_cast<std::uint32_t>(sizeof(VolumetricTerrainGpuVertex));
    const std::uint32_t indexBytes = totalPaddedIndices * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    const std::uint32_t indexStagingOffsetBytes = alignUpToSixteenBytes(vertexBytes);
    const std::uint32_t totalStagingBytes = indexStagingOffsetBytes + indexBytes;
    if (vertexBytes == 0U || indexBytes == 0U ||
        !ensureVolumetricUploadTransferBuffer(device, arenaState, totalStagingBytes)) {
        return false;
    }

    void* mappedMemory = SDL_MapGPUTransferBuffer(device, arenaState.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* baseBytes = static_cast<std::uint8_t*>(mappedMemory);
    auto* vertexWriteCursor = reinterpret_cast<VolumetricTerrainGpuVertex*>(baseBytes);
    auto* indexWriteCursor = reinterpret_cast<std::uint16_t*>(baseBytes + indexStagingOffsetBytes);
    for (const PackedVolumetricBrickPayload& payload : payloads) {
        std::memcpy(vertexWriteCursor, payload.vertices.data(),
                    payload.vertices.size() * sizeof(VolumetricTerrainGpuVertex));
        vertexWriteCursor += payload.vertices.size();
        std::memcpy(indexWriteCursor, payload.paddedIndices.data(),
                    payload.paddedIndices.size() * sizeof(std::uint16_t));
        indexWriteCursor += payload.paddedIndices.size();
    }
    SDL_UnmapGPUTransferBuffer(device, arenaState.transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation vertexSource{arenaState.transferBuffer, 0U};
    const SDL_GPUBufferRegion vertexDestination{
        arenaState.vertexStorageBuffer,
        destinationFirstVertex * static_cast<std::uint32_t>(sizeof(VolumetricTerrainGpuVertex)),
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

inline void recordUploadedVolumetricBrickSlots(VolumetricTerrainGpuArenaState& arenaState,
                                               std::span<const PackedVolumetricBrickPayload> payloads,
                                               std::uint32_t& vertexCursorInOut, std::uint32_t& indexCursorInOut,
                                               bool trackPendingMutations) {
    for (const PackedVolumetricBrickPayload& payload : payloads) {
        const auto vertexCount = static_cast<std::uint32_t>(payload.vertices.size());
        const auto paddedIndexCount = static_cast<std::uint32_t>(payload.paddedIndices.size());
        if (trackPendingMutations) {
            std::optional<VolumetricTerrainGpuBrickSlot> previousSlot;
            if (const auto previousIterator = arenaState.residentBricks.find(payload.key);
                previousIterator != arenaState.residentBricks.end()) {
                previousSlot = previousIterator->second;
            }
            arenaState.pendingSlotMutations.push_back(PendingVolumetricGpuSlotMutation{
                .key = payload.key,
                .previousSlot = previousSlot,
            });
        }
        arenaState.residentBricks.insert_or_assign(payload.key, VolumetricTerrainGpuBrickSlot{
                                                                    .key = payload.key,
                                                                    .firstVertex = vertexCursorInOut,
                                                                    .vertexCount = vertexCount,
                                                                    .firstIndex = indexCursorInOut,
                                                                    .indexCount = payload.triangleIndexCount,
                                                                    .paddedIndexCount = paddedIndexCount,
                                                                    .minimumCurvedMeters = payload.minimumCurvedMeters,
                                                                    .maximumCurvedMeters = payload.maximumCurvedMeters,
                                                                    .lastUsedFrame = payload.lastUsedFrame,
                                                                    .staleContent = payload.staleContent,
                                                                });
        vertexCursorInOut += vertexCount;
        indexCursorInOut += paddedIndexCount;
    }
}

} // namespace derivean::render::world::detail
