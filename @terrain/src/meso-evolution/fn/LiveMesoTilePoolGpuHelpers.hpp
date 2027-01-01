#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::terrain::meso_evolution::detail {

[[nodiscard]] inline SDL_GPUTexture* createTexture2dArray(SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat format,
                                                          std::uint32_t dimension, std::uint32_t layerCount,
                                                          SDL_GPUTextureUsageFlags usageFlags) noexcept {
    if (gpuDevice == nullptr || dimension == 0U || layerCount == 0U) {
        return nullptr;
    }
    const SDL_GPUTextureCreateInfo textureInformation{
        .type = SDL_GPU_TEXTURETYPE_2D_ARRAY,
        .format = format,
        .usage = usageFlags,
        .width = dimension,
        .height = dimension,
        .layer_count_or_depth = layerCount,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(gpuDevice, &textureInformation);
}

[[nodiscard]] inline SDL_GPUTexture* createTexture2d(SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat format,
                                                     std::uint32_t dimension,
                                                     SDL_GPUTextureUsageFlags usageFlags) noexcept {
    if (gpuDevice == nullptr || dimension == 0U) {
        return nullptr;
    }
    const SDL_GPUTextureCreateInfo textureInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = format,
        .usage = usageFlags,
        .width = dimension,
        .height = dimension,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(gpuDevice, &textureInformation);
}

inline void releaseGpuTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTexture*& texture) noexcept {
    if (gpuDevice != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice, texture);
    }
    texture = nullptr;
}

inline void releaseGpuBuffer(SDL_GPUDevice* gpuDevice, SDL_GPUBuffer*& buffer) noexcept {
    if (gpuDevice != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, buffer);
    }
    buffer = nullptr;
}

inline void releaseGpuTransferBuffer(SDL_GPUDevice* gpuDevice, SDL_GPUTransferBuffer*& transferBuffer) noexcept {
    if (gpuDevice != nullptr && transferBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    }
    transferBuffer = nullptr;
}

inline void releaseGpuComputePipeline(SDL_GPUDevice* gpuDevice, SDL_GPUComputePipeline*& pipeline) noexcept {
    if (gpuDevice != nullptr && pipeline != nullptr) {
        SDL_ReleaseGPUComputePipeline(gpuDevice, pipeline);
    }
    pipeline = nullptr;
}

inline void releaseGpuSampler(SDL_GPUDevice* gpuDevice, SDL_GPUSampler*& sampler) noexcept {
    if (gpuDevice != nullptr && sampler != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice, sampler);
    }
    sampler = nullptr;
}

} // namespace derivean::terrain::meso_evolution::detail
