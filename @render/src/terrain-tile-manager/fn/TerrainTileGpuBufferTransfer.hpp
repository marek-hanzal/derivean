#pragma once

#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "terrain-tile-manager/schema/CompiledTerrainTile.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <span>

namespace derivean::render::terrainTileManager::detail {

[[nodiscard]] inline std::uint32_t alignUpToSixteenBytes(std::uint32_t byteCount) noexcept {
    return (byteCount + 15U) & ~15U;
}

[[nodiscard]] inline bool ensureUploadTransferBuffer(SDL_GPUDevice* device, SDL_GPUTransferBuffer*& transferBufferInOut,
                                                     std::uint32_t& transferCapacityBytesInOut,
                                                     std::uint32_t requiredBytes) noexcept {
    if (transferBufferInOut != nullptr && transferCapacityBytesInOut >= requiredBytes) {
        return true;
    }
    const std::uint32_t capacityBytes = std::bit_ceil(std::max<std::uint32_t>(requiredBytes, 65'536U));
    const SDL_GPUTransferBufferCreateInfo createInformation{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, capacityBytes, 0U};
    SDL_GPUTransferBuffer* replacementTransfer = SDL_CreateGPUTransferBuffer(device, &createInformation);
    if (replacementTransfer == nullptr) {
        return false;
    }
    if (transferBufferInOut != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBufferInOut);
    }
    transferBufferInOut = replacementTransfer;
    transferCapacityBytesInOut = capacityBytes;
    return true;
}

[[nodiscard]] inline bool ensureGrowOnlyGpuBuffer(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usageFlags,
                                                  std::uint32_t elementStrideBytes, std::uint32_t requiredElements,
                                                  std::uint32_t initialElements, std::uint32_t maximumElements,
                                                  SDL_GPUBuffer*& gpuBufferInOut,
                                                  std::uint32_t& capacityElementsInOut) noexcept {
    const std::uint32_t targetElements =
        std::min(maximumElements, std::bit_ceil(std::max(requiredElements, initialElements)));
    if (requiredElements > targetElements) {
        return false;
    }
    if (gpuBufferInOut != nullptr && capacityElementsInOut >= requiredElements) {
        return true;
    }
    const SDL_GPUBufferCreateInfo createInformation{usageFlags, targetElements * elementStrideBytes, 0U};
    SDL_GPUBuffer* replacementBuffer = SDL_CreateGPUBuffer(device, &createInformation);
    if (replacementBuffer == nullptr) {
        return false;
    }
    if (gpuBufferInOut != nullptr) {
        SDL_ReleaseGPUBuffer(device, gpuBufferInOut);
    }
    gpuBufferInOut = replacementBuffer;
    capacityElementsInOut = targetElements;
    return true;
}

[[nodiscard]] inline bool uploadContiguousVolumetricTiles(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
    TerrainTileGpuArenaState::VolumetricSolidArena& volumetricArena,
    std::span<const std::shared_ptr<const CompiledTerrainTile>> tiles, std::uint32_t destinationFirstVertex,
    std::uint32_t destinationFirstIndex, bool cycleDestinationBuffers, std::size_t& uploadedBytesOut) noexcept {
    uploadedBytesOut = 0U;
    std::uint32_t totalVertices = 0U;
    std::uint32_t totalPaddedIndices = 0U;
    for (const auto& tile : tiles) {
        totalVertices += static_cast<std::uint32_t>(tile->volumetricSolidVertices.size());
        totalPaddedIndices += static_cast<std::uint32_t>(tile->volumetricSolidPaddedIndices.size());
    }
    const std::uint32_t vertexBytes =
        totalVertices * static_cast<std::uint32_t>(sizeof(world::VolumetricTerrainGpuVertex));
    const std::uint32_t indexBytes = totalPaddedIndices * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    if (vertexBytes == 0U || indexBytes == 0U) {
        return true;
    }
    const std::uint32_t indexStagingOffsetBytes = alignUpToSixteenBytes(vertexBytes);
    const std::uint32_t totalStagingBytes = indexStagingOffsetBytes + indexBytes;
    if (!ensureUploadTransferBuffer(device, volumetricArena.transferBuffer, volumetricArena.transferCapacityBytes,
                                    totalStagingBytes)) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(device, volumetricArena.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* baseBytes = static_cast<std::uint8_t*>(mappedMemory);
    auto* vertexCursor = reinterpret_cast<world::VolumetricTerrainGpuVertex*>(baseBytes);
    auto* indexCursor = reinterpret_cast<std::uint16_t*>(baseBytes + indexStagingOffsetBytes);
    for (const auto& tile : tiles) {
        std::memcpy(vertexCursor, tile->volumetricSolidVertices.data(),
                    tile->volumetricSolidVertices.size() * sizeof(world::VolumetricTerrainGpuVertex));
        vertexCursor += tile->volumetricSolidVertices.size();
        std::memcpy(indexCursor, tile->volumetricSolidPaddedIndices.data(),
                    tile->volumetricSolidPaddedIndices.size() * sizeof(std::uint16_t));
        indexCursor += tile->volumetricSolidPaddedIndices.size();
    }
    SDL_UnmapGPUTransferBuffer(device, volumetricArena.transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation vertexSource{volumetricArena.transferBuffer, 0U};
    const SDL_GPUBufferRegion vertexDestination{
        volumetricArena.vertexStorageBuffer,
        destinationFirstVertex * static_cast<std::uint32_t>(sizeof(world::VolumetricTerrainGpuVertex)),
        vertexBytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &vertexSource, &vertexDestination, cycleDestinationBuffers);

    const SDL_GPUTransferBufferLocation indexSource{volumetricArena.transferBuffer, indexStagingOffsetBytes};
    const SDL_GPUBufferRegion indexDestination{
        volumetricArena.indexBuffer,
        destinationFirstIndex * static_cast<std::uint32_t>(sizeof(std::uint16_t)),
        indexBytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &indexSource, &indexDestination, cycleDestinationBuffers);
    SDL_EndGPUCopyPass(copyPass);

    uploadedBytesOut = static_cast<std::size_t>(vertexBytes) + static_cast<std::size_t>(indexBytes);
    return true;
}

[[nodiscard]] inline bool uploadContiguousFluidTiles(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, TerrainTileGpuArenaState::FluidVertexArena& fluidArena,
    std::span<const std::shared_ptr<const CompiledTerrainTile>> tiles, std::uint32_t destinationFirstVertex,
    bool cycleDestinationBuffers, std::size_t& uploadedBytesOut) noexcept {
    uploadedBytesOut = 0U;
    std::uint32_t totalVertices = 0U;
    for (const auto& tile : tiles) {
        totalVertices += static_cast<std::uint32_t>(tile->fluidTile.vertices.size());
    }
    const std::uint32_t vertexBytes =
        totalVertices * static_cast<std::uint32_t>(sizeof(archetypeFluid::ArchetypeFluidGpuVertex));
    if (vertexBytes == 0U) {
        return true;
    }
    if (!ensureUploadTransferBuffer(device, fluidArena.transferBuffer, fluidArena.transferCapacityBytes, vertexBytes)) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(device, fluidArena.transferBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* vertexCursor = static_cast<archetypeFluid::ArchetypeFluidGpuVertex*>(mappedMemory);
    for (const auto& tile : tiles) {
        std::memcpy(vertexCursor, tile->fluidTile.vertices.data(),
                    tile->fluidTile.vertices.size() * sizeof(archetypeFluid::ArchetypeFluidGpuVertex));
        vertexCursor += tile->fluidTile.vertices.size();
    }
    SDL_UnmapGPUTransferBuffer(device, fluidArena.transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation vertexSource{fluidArena.transferBuffer, 0U};
    const SDL_GPUBufferRegion vertexDestination{
        fluidArena.vertexStorageBuffer,
        destinationFirstVertex * static_cast<std::uint32_t>(sizeof(archetypeFluid::ArchetypeFluidGpuVertex)),
        vertexBytes,
    };
    SDL_UploadToGPUBuffer(copyPass, &vertexSource, &vertexDestination, cycleDestinationBuffers);
    SDL_EndGPUCopyPass(copyPass);

    uploadedBytesOut = static_cast<std::size_t>(vertexBytes);
    return true;
}

} // namespace derivean::render::terrainTileManager::detail
