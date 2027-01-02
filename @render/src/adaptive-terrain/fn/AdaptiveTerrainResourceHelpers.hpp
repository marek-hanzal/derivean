#pragma once

#include "adaptive-terrain/constant/AdaptiveTerrainConstants.hpp"
#include "adaptive-terrain/schema/AdaptiveTerrainResources.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/BuildStaticMeshletIndexTable.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletQuantizationBounds.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletVertex.hpp"
#include "unified-memory/fn/UploadUnifiedResourcesHelpers.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace derivean::render::adaptiveTerrain::detail {

inline void releaseBufferIfValid(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

inline void releaseTextureIfValid(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

[[nodiscard]] inline SDL_GPUBuffer* createStorageBuffer(SDL_GPUDevice* device, SDL_GPUBufferUsageFlags usage,
                                                        std::uint32_t byteSize) noexcept {
    const SDL_GPUBufferCreateInfo createInfo{
        .usage = usage,
        .size = byteSize,
        .props = 0U,
    };
    return SDL_CreateGPUBuffer(device, &createInfo);
}

inline void releaseAdaptiveTerrainResources(SDL_GPUDevice* device, AdaptiveTerrainResources& resources) noexcept {
    for (AdaptiveTerrainFrameSlot& slot : resources.frameSlots) {
        releaseBufferIfValid(device, slot.nodeQueueBufferA);
        releaseBufferIfValid(device, slot.nodeQueueBufferB);
        releaseBufferIfValid(device, slot.nodeDecisionsBuffer);
        releaseBufferIfValid(device, slot.leafPatchNodesBuffer);
        releaseBufferIfValid(device, slot.quadtreeCountersBuffer);
        releaseBufferIfValid(device, slot.indirectDispatchBufferEven);
        releaseBufferIfValid(device, slot.indirectDispatchBufferOdd);
        releaseBufferIfValid(device, slot.patchVerticesBuffer);
        releaseBufferIfValid(device, slot.patchQuantizationBoundsBuffer);
        releaseBufferIfValid(device, slot.hardwareVisibleLeafIndicesBuffer);
        releaseBufferIfValid(device, slot.softwareVisibleLeafIndicesBuffer);
        releaseBufferIfValid(device, slot.rasterQueueIndirectCommandsBuffer);
    }
    releaseBufferIfValid(device, resources.staticPatchIndexBuffer);
    releaseBufferIfValid(device, resources.dummyIndirectDispatchBuffer);
    releaseTextureIfValid(device, resources.fallbackHiZTexture);
    resources = {};
}

[[nodiscard]] inline bool allocateAdaptiveTerrainResources(SDL_GPUDevice* device,
                                                           AdaptiveTerrainResources& resources) noexcept {
    releaseAdaptiveTerrainResources(device, resources);
    const std::uint32_t queueBytes = adaptiveTerrainMaximumQueueNodes * adaptiveTerrainQuadtreeNodeByteSize;
    const std::uint32_t decisionBytes = adaptiveTerrainMaximumQueueNodes * sizeof(std::uint32_t);
    const std::uint32_t leafBytes = adaptiveTerrainMaximumLeafPatches * adaptiveTerrainQuadtreeNodeByteSize;
    const std::uint32_t counterBytes = adaptiveTerrainCounterWordCount * sizeof(std::uint32_t);
    const std::uint32_t indirectDispatchBytes = adaptiveTerrainIndirectDispatchBufferWordCount * sizeof(std::uint32_t);
    const std::uint32_t vertexBytes = adaptiveTerrainMaximumLeafPatches *
                                      gpuMeshlets::gpuTerrainMeshletSurfaceVertexCount *
                                      static_cast<std::uint32_t>(sizeof(gpuMeshlets::GpuTerrainMeshletVertex));
    const std::uint32_t quantizationBoundsBytes =
        adaptiveTerrainMaximumLeafPatches *
        static_cast<std::uint32_t>(sizeof(gpuMeshlets::GpuTerrainMeshletQuantizationBounds));
    const std::uint32_t visibleLeafListBytes = adaptiveTerrainMaximumLeafPatches * sizeof(std::uint32_t);
    const std::uint32_t rasterQueueCommandsBytes = adaptiveTerrainRasterQueueCommandWordCount * sizeof(std::uint32_t);
    const std::uint32_t index16Bytes = gpuMeshlets::gpuTerrainMeshletTotalIndexCount * sizeof(std::uint16_t);

    const SDL_GPUBufferUsageFlags queueUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;
    const SDL_GPUBufferUsageFlags counterUsage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                 SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                 SDL_GPU_BUFFERUSAGE_INDIRECT;
    const SDL_GPUBufferUsageFlags indirectDispatchUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT;
    const SDL_GPUBufferUsageFlags vertexUsage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE |
                                                SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                                                SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    const SDL_GPUBufferUsageFlags hardwareVisibleUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    for (AdaptiveTerrainFrameSlot& slot : resources.frameSlots) {
        slot.nodeQueueBufferA = createStorageBuffer(device, queueUsage, queueBytes);
        slot.nodeQueueBufferB = createStorageBuffer(device, queueUsage, queueBytes);
        slot.nodeDecisionsBuffer = createStorageBuffer(device, queueUsage, decisionBytes);
        slot.leafPatchNodesBuffer = createStorageBuffer(device, queueUsage, leafBytes);
        slot.quadtreeCountersBuffer = createStorageBuffer(device, counterUsage, counterBytes);
        slot.indirectDispatchBufferEven = createStorageBuffer(device, indirectDispatchUsage, indirectDispatchBytes);
        slot.indirectDispatchBufferOdd = createStorageBuffer(device, indirectDispatchUsage, indirectDispatchBytes);
        slot.patchVerticesBuffer = createStorageBuffer(device, vertexUsage, vertexBytes);
        slot.patchQuantizationBoundsBuffer = createStorageBuffer(device, vertexUsage, quantizationBoundsBytes);
        slot.hardwareVisibleLeafIndicesBuffer = createStorageBuffer(device, hardwareVisibleUsage, visibleLeafListBytes);
        slot.softwareVisibleLeafIndicesBuffer = createStorageBuffer(device, queueUsage, visibleLeafListBytes);
        slot.rasterQueueIndirectCommandsBuffer = createStorageBuffer(device, counterUsage, rasterQueueCommandsBytes);
    }
    resources.staticPatchIndexBuffer =
        createStorageBuffer(device, SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, index16Bytes);
    resources.dummyIndirectDispatchBuffer =
        createStorageBuffer(device, SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, indirectDispatchBytes);
    const SDL_GPUTextureCreateInfo fallbackHiZInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_R32_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = 1U,
        .height = 1U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    resources.fallbackHiZTexture = SDL_CreateGPUTexture(device, &fallbackHiZInfo);
    if (!resources.isComplete()) {
        releaseAdaptiveTerrainResources(device, resources);
        return false;
    }
    const std::size_t bytesPerSlot = static_cast<std::size_t>(queueBytes) * 2U + decisionBytes + leafBytes +
                                     counterBytes + static_cast<std::size_t>(indirectDispatchBytes) * 2U + vertexBytes +
                                     quantizationBoundsBytes + static_cast<std::size_t>(visibleLeafListBytes) * 2U +
                                     rasterQueueCommandsBytes;
    resources.allocatedGpuBytes =
        bytesPerSlot * adaptiveTerrainFrameSlotCount + index16Bytes + indirectDispatchBytes + 4U;
    return true;
}

[[nodiscard]] inline bool uploadAdaptiveTerrainStaticResources(SDL_GPUDevice* device,
                                                               SDL_GPUCommandBuffer* commandBuffer,
                                                               const AdaptiveTerrainResources& resources) noexcept {
    const std::uint32_t index16Bytes = gpuMeshlets::gpuTerrainMeshletTotalIndexCount * sizeof(std::uint16_t);
    const std::array<std::uint16_t, gpuMeshlets::gpuTerrainMeshletTotalIndexCount> indices16 =
        gpuMeshlets::buildStaticMeshletIndexTable();
    if (!unifiedMemory::uploadBufferViaUnifiedRingOrStaged(device, commandBuffer, resources.staticPatchIndexBuffer, 0U,
                                                           indices16.data(), index16Bytes, false)) {
        return false;
    }

    // Clear 1x1 fallback Hi-Z texture once to 0.0 (Reversed-Z far plane = never occludes).
    const SDL_GPUColorTargetInfo clearHiZTarget{
        .texture = resources.fallbackHiZTexture,
        .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 0.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(commandBuffer, &clearHiZTarget, 1U, nullptr);
    if (clearPass == nullptr) {
        return false;
    }
    SDL_EndGPURenderPass(clearPass);
    return true;
}

} // namespace derivean::render::adaptiveTerrain::detail
