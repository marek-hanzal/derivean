#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/ArchetypeInstanceGpuHelpers.hpp"
#include "archetype-instances/fn/BuildArchetypeInstanceBaseMeshes.hpp"
#include "archetype-instances/schema/ArchetypeInstanceDrawBucket.hpp"
#include "archetype-instances/schema/ArchetypeInstanceGpuRecord.hpp"
#include "archetype-instances/schema/ArchetypeInstanceMeshRange.hpp"
#include "archetype-instances/schema/CompiledTileArchetypeInstances.hpp"
#include "device/fn/UploadDeviceBuffers.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <glm/vec2.hpp>
#include <span>
#include <utility>
#include <vector>

namespace derivean::render::archetypeInstances::detail {

[[nodiscard]] inline bool matchesUploadedTileSignature(
    std::span<const CompiledTileArchetypeInstances* const> currentTiles,
    const std::vector<std::pair<const CompiledTileArchetypeInstances*, std::uint64_t>>& cachedSignature) noexcept {
    if (currentTiles.size() != cachedSignature.size()) {
        return false;
    }
    for (std::size_t index = 0U; index < currentTiles.size(); ++index) {
        const CompiledTileArchetypeInstances* pointer = currentTiles[index];
        const std::uint64_t serial = pointer != nullptr ? pointer->contentSerial : 0U;
        if (pointer != cachedSignature[index].first || serial != cachedSignature[index].second) {
            return false;
        }
    }
    return true;
}

inline void recordUploadedTileSignature(
    std::span<const CompiledTileArchetypeInstances* const> sourceTiles,
    std::vector<std::pair<const CompiledTileArchetypeInstances*, std::uint64_t>>& destinationSignature) {
    destinationSignature.clear();
    destinationSignature.reserve(sourceTiles.size());
    for (const CompiledTileArchetypeInstances* pointer : sourceTiles) {
        destinationSignature.emplace_back(pointer, pointer != nullptr ? pointer->contentSerial : 0U);
    }
}

[[nodiscard]] inline bool ensureInstanceGpuBufferCapacity(SDL_GPUDevice* device, std::uint32_t requiredRecordCount,
                                                          SDL_GPUBuffer*& storageBufferInOut,
                                                          SDL_GPUTransferBuffer*& transferBufferInOut,
                                                          std::uint32_t& capacityCountInOut) {
    if (capacityCountInOut >= requiredRecordCount && storageBufferInOut != nullptr && transferBufferInOut != nullptr) {
        return true;
    }
    const std::uint32_t clampedRequired = std::min(requiredRecordCount, archetypeInstanceMaximumRecordCapacity);
    const std::uint32_t nextCapacity =
        std::min(archetypeInstanceMaximumRecordCapacity,
                 std::bit_ceil(std::max(clampedRequired, archetypeInstanceInitialRecordCapacity)));
    const std::uint32_t nextBytes = nextCapacity * static_cast<std::uint32_t>(sizeof(ArchetypeInstanceGpuRecord));
    const SDL_GPUBufferCreateInfo storageInfo{SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, nextBytes, 0U};
    const SDL_GPUTransferBufferCreateInfo transferInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, nextBytes, 0U};
    SDL_GPUBuffer* nextStorage = SDL_CreateGPUBuffer(device, &storageInfo);
    if (nextStorage == nullptr) {
        return false;
    }
    SDL_GPUTransferBuffer* nextTransfer = SDL_CreateGPUTransferBuffer(device, &transferInfo);
    if (nextTransfer == nullptr) {
        SDL_ReleaseGPUBuffer(device, nextStorage);
        return false;
    }
    if (transferBufferInOut != nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBufferInOut);
    }
    if (storageBufferInOut != nullptr) {
        SDL_ReleaseGPUBuffer(device, storageBufferInOut);
    }
    storageBufferInOut = nextStorage;
    transferBufferInOut = nextTransfer;
    capacityCountInOut = nextCapacity;
    return true;
}

[[nodiscard]] inline bool ensureStaticBaseMeshLibraryUploaded(
    SDL_GPUDevice* device, SDL_GPUCopyPass* copyPass, SDL_GPUBuffer*& vertexStorageBufferInOut,
    SDL_GPUBuffer*& indexBufferInOut,
    std::array<ArchetypeInstanceMeshRange, archetypeInstanceCategoryCount>& categoryRangesInOut,
    std::size_t& staticMeshGpuBytesInOut, bool& pendingUploadFlagInOut) {
    if (vertexStorageBufferInOut != nullptr && indexBufferInOut != nullptr) {
        return true;
    }
    const ArchetypeInstanceMeshLibrary& library = acquireSharedArchetypeInstanceMeshLibrary();
    if (!library.valid()) {
        return false;
    }
    const auto vertexBytes = std::as_bytes(std::span{library.packedVertexWords});
    const auto indexBytes = std::as_bytes(std::span{library.triangleIndices});
    SDL_GPUBuffer* vertexBuffer =
        device::uploadGpuBuffer(device, SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, vertexBytes, copyPass);
    if (vertexBuffer == nullptr) {
        return false;
    }
    SDL_GPUBuffer* indexBuffer = device::uploadGpuBuffer(device, SDL_GPU_BUFFERUSAGE_INDEX, indexBytes, copyPass);
    if (indexBuffer == nullptr) {
        SDL_ReleaseGPUBuffer(device, vertexBuffer);
        return false;
    }
    vertexStorageBufferInOut = vertexBuffer;
    indexBufferInOut = indexBuffer;
    categoryRangesInOut = library.categoryRanges;
    staticMeshGpuBytesInOut = vertexBytes.size() + indexBytes.size();
    pendingUploadFlagInOut = true;
    return true;
}

inline void releaseArchetypeInstanceGpuBuffers(SDL_GPUDevice* device, SDL_GPUTransferBuffer*& transferBufferInOut,
                                               SDL_GPUBuffer*& storageBufferInOut,
                                               SDL_GPUBuffer*& meshVertexStorageBufferInOut,
                                               SDL_GPUBuffer*& meshIndexBufferInOut) noexcept {
    if (device != nullptr) {
        if (transferBufferInOut != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, transferBufferInOut);
        }
        if (storageBufferInOut != nullptr) {
            SDL_ReleaseGPUBuffer(device, storageBufferInOut);
        }
        if (meshVertexStorageBufferInOut != nullptr) {
            SDL_ReleaseGPUBuffer(device, meshVertexStorageBufferInOut);
        }
        if (meshIndexBufferInOut != nullptr) {
            SDL_ReleaseGPUBuffer(device, meshIndexBufferInOut);
        }
    }
    transferBufferInOut = nullptr;
    storageBufferInOut = meshVertexStorageBufferInOut = meshIndexBufferInOut = nullptr;
}

inline void bindArchetypeInstanceBaseGeometry(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                              SDL_GPUBuffer* instanceStorageBuffer,
                                              SDL_GPUBuffer* meshVertexStorageBuffer, SDL_GPUBuffer* meshIndexBuffer,
                                              const world::PlanetSurfaceUniforms& passUniforms) noexcept {
    const std::array<SDL_GPUBuffer*, 2U> vertexStorageBuffers{instanceStorageBuffer, meshVertexStorageBuffer};
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, vertexStorageBuffers.data(), 2U);
    const SDL_GPUBufferBinding indexBinding{meshIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &passUniforms, sizeof(passUniforms));
}

inline void issueArchetypeInstanceCategoryDraw(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    const std::array<ArchetypeInstanceMeshRange, archetypeInstanceCategoryCount>& meshCategoryRanges,
    glm::vec2 observerChartMeters, float observerAltitudeMeters, const ArchetypeInstanceDrawBucket& bucket,
    std::uint32_t instanceCount) noexcept {
    const std::uint32_t categoryIndex = resolveArchetypeInstanceCategoryIndex(bucket.categoryCode);
    if (instanceCount == 0U || categoryIndex >= archetypeInstanceCategoryCount) {
        return;
    }
    const ArchetypeInstanceMeshRange& meshRange = meshCategoryRanges[categoryIndex];
    if (meshRange.indexCount < 3U) {
        return;
    }
    const ArchetypeInstanceBatchUniforms batchUniforms{
        .firstInstanceOffset = bucket.firstInstance,
        .categoryCode = bucket.categoryCode,
        .observerChartEastMeters = observerChartMeters.x,
        .observerChartSouthMeters = observerChartMeters.y,
        .observerAltitudeMeters = observerAltitudeMeters,
    };
    SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
    SDL_DrawGPUIndexedPrimitives(renderPass, meshRange.indexCount, instanceCount, meshRange.firstIndex, 0, 0U);
}

[[nodiscard]] inline bool stageAndUploadInstanceRecordBuffer(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
    std::span<const CompiledTileArchetypeInstances* const> cameraVisibleTiles,
    std::span<const CompiledTileArchetypeInstances* const> shadowOnlyTiles,
    const std::array<ArchetypeInstanceDrawBucket, archetypeInstanceCategoryCount>& stagedBuckets,
    std::uint32_t totalRecordCount, SDL_GPUBuffer*& instanceStorageBufferInOut,
    SDL_GPUTransferBuffer*& instanceTransferBufferInOut, std::uint32_t& instanceCapacityCountInOut,
    SDL_GPUBuffer*& meshVertexStorageBufferInOut, SDL_GPUBuffer*& meshIndexBufferInOut,
    std::array<ArchetypeInstanceMeshRange, archetypeInstanceCategoryCount>& meshCategoryRangesInOut,
    std::size_t& staticMeshGpuBytesInOut, bool& hasPendingStaticMeshUploadInOut, std::uint32_t& uploadedBytesOut) {
    if (!ensureInstanceGpuBufferCapacity(device, totalRecordCount, instanceStorageBufferInOut,
                                         instanceTransferBufferInOut, instanceCapacityCountInOut)) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(device, instanceTransferBufferInOut, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    copyBucketedTileInstancesToStaging(cameraVisibleTiles, shadowOnlyTiles, stagedBuckets,
                                       static_cast<ArchetypeInstanceGpuRecord*>(mappedMemory));
    SDL_UnmapGPUTransferBuffer(device, instanceTransferBufferInOut);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    if (!ensureStaticBaseMeshLibraryUploaded(device, copyPass, meshVertexStorageBufferInOut, meshIndexBufferInOut,
                                             meshCategoryRangesInOut, staticMeshGpuBytesInOut,
                                             hasPendingStaticMeshUploadInOut)) {
        SDL_EndGPUCopyPass(copyPass);
        return false;
    }
    uploadedBytesOut = totalRecordCount * static_cast<std::uint32_t>(sizeof(ArchetypeInstanceGpuRecord));
    const SDL_GPUTransferBufferLocation sourceLocation{instanceTransferBufferInOut, 0U};
    const SDL_GPUBufferRegion destinationRegion{instanceStorageBufferInOut, 0U, uploadedBytesOut};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, true);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::archetypeInstances::detail
