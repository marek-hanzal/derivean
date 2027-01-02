#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-fluid/schema/GpuFluidMeshletDescriptor.hpp"
#include "gpu-fluid/schema/GpuFluidMeshletVertex.hpp"
#include "gpu-meshlets/constant/GpuTerrainMeshletConstants.hpp"
#include "gpu-meshlets/fn/GpuTerrainMeshletBufferResources.hpp"
#include "volumetric-shadows/constant/VolumetricShadowMapConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace derivean::render::gpuFluid {

struct GpuFluidBufferResources {
    SDL_GPUBuffer* fluidMeshletVerticesBuffer = nullptr;
    SDL_GPUBuffer* fluidMeshletDescriptorsBuffer = nullptr;
    SDL_GPUBuffer* visibleFluidIndicesBuffer = nullptr;
    SDL_GPUBuffer* indirectCommandsBuffer = nullptr;
    SDL_GPUBuffer* cullCountersBuffer = nullptr;
    SDL_GPUTexture* fallbackColorTexture2d = nullptr;
    SDL_GPUTexture* fallbackDepthTexture2d = nullptr;
    SDL_GPUTexture* fallbackHiZTexture = nullptr;
    SDL_GPUBuffer* fallbackVolumetricBeerShadowBuffer = nullptr;
    std::size_t allocatedBaseGpuBytes = 0U;
};

inline void releaseGpuFluidBufferResources(SDL_GPUDevice* device, GpuFluidBufferResources& resources) noexcept {
    if (device != nullptr) {
        gpuMeshlets::releaseGpuBufferIfValid(device, resources.fluidMeshletVerticesBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resources.fluidMeshletDescriptorsBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resources.visibleFluidIndicesBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resources.indirectCommandsBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resources.cullCountersBuffer);
        gpuMeshlets::releaseGpuBufferIfValid(device, resources.fallbackVolumetricBeerShadowBuffer);
        device::releaseTextureIfValid(device, resources.fallbackColorTexture2d);
        device::releaseTextureIfValid(device, resources.fallbackDepthTexture2d);
        device::releaseTextureIfValid(device, resources.fallbackHiZTexture);
    }
    resources = {};
}

[[nodiscard]] inline bool createGpuFluidBufferResources(SDL_GPUDevice* device,
                                                        GpuFluidBufferResources& resourcesOut) noexcept {
    if (device == nullptr) {
        return false;
    }
    const auto createBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) noexcept {
        const SDL_GPUBufferCreateInfo bufferCreateDescription{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(device, &bufferCreateDescription);
    };

    constexpr std::uint32_t verticesBytes = gpuFluidMeshletTotalCount * gpuMeshlets::gpuTerrainMeshletTotalVertexCount *
                                            static_cast<std::uint32_t>(sizeof(GpuFluidMeshletVertex));
    constexpr std::uint32_t descriptorsBytes =
        gpuFluidMeshletTotalCount * static_cast<std::uint32_t>(sizeof(GpuFluidMeshletDescriptor));
    constexpr std::uint32_t visibleIndicesBytes =
        gpuFluidIndirectSlotCount * gpuFluidMeshletTotalCount * static_cast<std::uint32_t>(sizeof(std::uint32_t));
    constexpr std::uint32_t indirectBytes =
        gpuFluidIndirectSlotCount * static_cast<std::uint32_t>(sizeof(SDL_GPUIndexedIndirectDrawCommand));
    constexpr std::uint32_t countersBytes = 16U;

    resourcesOut.fluidMeshletVerticesBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ |
                         SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
                     verticesBytes);
    resourcesOut.fluidMeshletDescriptorsBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, descriptorsBytes);
    resourcesOut.visibleFluidIndicesBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, visibleIndicesBytes);
    resourcesOut.indirectCommandsBuffer =
        createBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT, indirectBytes);
    resourcesOut.cullCountersBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, countersBytes);

    constexpr SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    resourcesOut.fallbackColorTexture2d =
        device::createTexture2d(device, 1U, 1U, gpuFluidHdrColorFormat, fallbackUsage);
    resourcesOut.fallbackDepthTexture2d =
        device::createTexture2d(device, 1U, 1U, gpuFluidDepthCopyFormat, fallbackUsage);
    resourcesOut.fallbackHiZTexture =
        device::createTexture2d(device, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, fallbackUsage);
    resourcesOut.fallbackVolumetricBeerShadowBuffer = createBuffer(
        SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, volumetricShadows::volumetricBeerShadowFallbackBufferByteSize);

    const bool allAllocated =
        resourcesOut.fluidMeshletVerticesBuffer != nullptr && resourcesOut.fluidMeshletDescriptorsBuffer != nullptr &&
        resourcesOut.visibleFluidIndicesBuffer != nullptr && resourcesOut.indirectCommandsBuffer != nullptr &&
        resourcesOut.cullCountersBuffer != nullptr && resourcesOut.fallbackColorTexture2d != nullptr &&
        resourcesOut.fallbackDepthTexture2d != nullptr && resourcesOut.fallbackHiZTexture != nullptr &&
        resourcesOut.fallbackVolumetricBeerShadowBuffer != nullptr;
    if (!allAllocated) {
        releaseGpuFluidBufferResources(device, resourcesOut);
        return false;
    }

    resourcesOut.allocatedBaseGpuBytes = static_cast<std::size_t>(verticesBytes) + descriptorsBytes +
                                         visibleIndicesBytes + indirectBytes + countersBytes;
    return true;
}

[[nodiscard]] inline bool clearGpuFluidFallbackTextures(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                        const GpuFluidBufferResources& resources) noexcept {
    if (!device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackColorTexture2d, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackDepthTexture2d, 0.0f) ||
        !device::clearSinglePixelFallbackTexture(commandBuffer, resources.fallbackHiZTexture, 0.0f)) {
        return false;
    }
    return device::uploadZeroedFallbackStorageBuffer(device, commandBuffer,
                                                     resources.fallbackVolumetricBeerShadowBuffer,
                                                     volumetricShadows::volumetricBeerShadowFallbackBufferByteSize);
}

} // namespace derivean::render::gpuFluid
