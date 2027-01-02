#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/BuildStaticMeshletIndexTable.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletDescriptor.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletQuantizationBounds.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletVertex.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <glm/vec4.hpp>
#include <optional>

namespace derivean::render::gpuMeshlets {

struct GpuTerrainMeshletBufferResources {
    SDL_GPUTexture* fallbackHiZTexture = nullptr;
    SDL_GPUBuffer* staticIndexBuffer = nullptr;
    SDL_GPUBuffer* meshletVerticesBuffer = nullptr;
    SDL_GPUBuffer* meshletDescriptorsBuffer = nullptr;
    SDL_GPUBuffer* meshletQuantizationBoundsBuffer = nullptr;
    SDL_GPUBuffer* visibleMeshletIndicesBuffer = nullptr;
    SDL_GPUBuffer* occludedCandidateBuffer = nullptr;
    SDL_GPUBuffer* passTwoDummySinkBuffer = nullptr;
    SDL_GPUBuffer* indirectCommandsBuffer = nullptr;
    SDL_GPUBuffer* cullCountersBuffer = nullptr;
    SDL_GPUTransferBuffer* staticIndexTransferBuffer = nullptr;
    std::size_t allocatedGpuBytes = 0U;
};

[[nodiscard]] inline glm::vec4 computeHiZViewportNormalizedOriginAndScale(const std::optional<SDL_Rect>& viewport,
                                                                          std::uint32_t hiZWidthPixels,
                                                                          std::uint32_t hiZHeightPixels) noexcept {
    if (!viewport || viewport->w <= 0 || viewport->h <= 0 || hiZWidthPixels == 0U || hiZHeightPixels == 0U) {
        return {0.0f, 0.0f, 1.0f, 1.0f};
    }
    const float inverseWidth = 1.0f / static_cast<float>(hiZWidthPixels);
    const float inverseHeight = 1.0f / static_cast<float>(hiZHeightPixels);
    return {
        static_cast<float>(std::max(viewport->x, 0)) * inverseWidth,
        static_cast<float>(std::max(viewport->y, 0)) * inverseHeight,
        static_cast<float>(viewport->w) * inverseWidth,
        static_cast<float>(viewport->h) * inverseHeight,
    };
}

inline void releaseGpuBufferIfValid(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

inline void releaseGpuTerrainMeshletBufferResources(SDL_GPUDevice* device,
                                                    GpuTerrainMeshletBufferResources& resources) noexcept {
    if (device != nullptr) {
        if (resources.staticIndexTransferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(device, resources.staticIndexTransferBuffer);
        }
        releaseGpuBufferIfValid(device, resources.staticIndexBuffer);
        releaseGpuBufferIfValid(device, resources.meshletVerticesBuffer);
        releaseGpuBufferIfValid(device, resources.meshletDescriptorsBuffer);
        releaseGpuBufferIfValid(device, resources.meshletQuantizationBoundsBuffer);
        releaseGpuBufferIfValid(device, resources.visibleMeshletIndicesBuffer);
        releaseGpuBufferIfValid(device, resources.occludedCandidateBuffer);
        releaseGpuBufferIfValid(device, resources.passTwoDummySinkBuffer);
        releaseGpuBufferIfValid(device, resources.indirectCommandsBuffer);
        releaseGpuBufferIfValid(device, resources.cullCountersBuffer);
        device::releaseTextureIfValid(device, resources.fallbackHiZTexture);
    }
    resources = {};
}

[[nodiscard]] inline bool createGpuTerrainMeshletBufferResources(
    SDL_GPUDevice* device, GpuTerrainMeshletBufferResources& resourcesOut) noexcept {
    if (device == nullptr) {
        return false;
    }
    const auto createBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) noexcept {
        const SDL_GPUBufferCreateInfo bufferCreateDescription{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(device, &bufferCreateDescription);
    };

    constexpr std::uint32_t indexBytes =
        gpuTerrainMeshletTotalIndexCount * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    constexpr std::uint32_t verticesBytes = gpuTerrainMeshletTotalCount * gpuTerrainMeshletSurfaceVertexCount *
                                            static_cast<std::uint32_t>(sizeof(GpuTerrainMeshletVertex));
    constexpr std::uint32_t descriptorsBytes =
        gpuTerrainMeshletTotalCount * static_cast<std::uint32_t>(sizeof(GpuTerrainMeshletDescriptor));
    constexpr std::uint32_t quantizationBoundsBytes =
        gpuTerrainMeshletTotalCount * static_cast<std::uint32_t>(sizeof(GpuTerrainMeshletQuantizationBounds));
    constexpr std::uint32_t visibleIndicesBytes =
        gpuTerrainIndirectSlotCount * gpuTerrainMeshletTotalCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t occludedBytes =
        gpuTerrainMeshletTotalCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t indirectBytes =
        gpuTerrainIndirectSlotCount * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand));
    constexpr std::uint32_t countersBytes = 16U;

    resourcesOut.staticIndexBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_INDEX | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, indexBytes);
    resourcesOut.meshletVerticesBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                         SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                     verticesBytes);
    resourcesOut.meshletDescriptorsBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, descriptorsBytes);
    resourcesOut.meshletQuantizationBoundsBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                         SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                     quantizationBoundsBytes);
    resourcesOut.visibleMeshletIndicesBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, visibleIndicesBytes);
    resourcesOut.occludedCandidateBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, occludedBytes);
    resourcesOut.passTwoDummySinkBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, occludedBytes);
    resourcesOut.indirectCommandsBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT, indirectBytes);
    resourcesOut.cullCountersBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, countersBytes);

    const SDL_GPUTransferBufferCreateInfo indexTransferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, indexBytes, 0U};
    resourcesOut.staticIndexTransferBuffer = SDL_CreateGPUTransferBuffer(device, &indexTransferDescription);
    resourcesOut.fallbackHiZTexture =
        device::createTexture2d(device, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT,
                                SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER, 1U);

    const bool allAllocated =
        resourcesOut.staticIndexBuffer != nullptr && resourcesOut.meshletVerticesBuffer != nullptr &&
        resourcesOut.meshletDescriptorsBuffer != nullptr && resourcesOut.meshletQuantizationBoundsBuffer != nullptr &&
        resourcesOut.visibleMeshletIndicesBuffer != nullptr && resourcesOut.occludedCandidateBuffer != nullptr &&
        resourcesOut.passTwoDummySinkBuffer != nullptr && resourcesOut.indirectCommandsBuffer != nullptr &&
        resourcesOut.cullCountersBuffer != nullptr && resourcesOut.staticIndexTransferBuffer != nullptr &&
        resourcesOut.fallbackHiZTexture != nullptr;
    if (!allAllocated) {
        releaseGpuTerrainMeshletBufferResources(device, resourcesOut);
        return false;
    }

    resourcesOut.allocatedGpuBytes = static_cast<std::size_t>(indexBytes) + verticesBytes + descriptorsBytes +
                                     quantizationBoundsBytes + visibleIndicesBytes + occludedBytes * 2ULL +
                                     indirectBytes + countersBytes + 4ULL;
    return true;
}

[[nodiscard]] inline bool uploadStaticTerrainMeshletIndexTable(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
    const GpuTerrainMeshletBufferResources& resources) noexcept {
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackHiZTexture, 0.0f)) {
        return false;
    }
    const auto indexTable = buildStaticMeshletIndexTable();
    const auto byteCount = static_cast<std::uint32_t>(indexTable.size() * sizeof(std::uint16_t));
    void* mappedPointer = SDL_MapGPUTransferBuffer(device, resources.staticIndexTransferBuffer, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(mappedPointer, indexTable.data(), byteCount);
    SDL_UnmapGPUTransferBuffer(device, resources.staticIndexTransferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{resources.staticIndexTransferBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{resources.staticIndexBuffer, 0U, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::gpuMeshlets
