#pragma once

#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "horizon-panorama/schema/HorizonPanoramaResources.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstring>

namespace derivean::render::horizonPanorama::detail {

inline constexpr std::uint32_t columnActiveCountsByteSize = horizonPanoramaWidthTexels * sizeof(std::uint32_t);

inline void releaseHorizonTextureIfValid(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

inline void releaseHorizonBufferIfValid(SDL_GPUDevice* device, SDL_GPUBuffer*& buffer) noexcept {
    if (device != nullptr && buffer != nullptr) {
        SDL_ReleaseGPUBuffer(device, buffer);
    }
    buffer = nullptr;
}

inline void releaseHorizonSamplerIfValid(SDL_GPUDevice* device, SDL_GPUSampler*& sampler) noexcept {
    if (device != nullptr && sampler != nullptr) {
        SDL_ReleaseGPUSampler(device, sampler);
    }
    sampler = nullptr;
}

[[nodiscard]] inline SDL_GPUTexture* createHorizonPanoramaTexture2d(SDL_GPUDevice* device, SDL_GPUTextureFormat format,
                                                                    std::uint32_t widthPixels,
                                                                    std::uint32_t heightPixels,
                                                                    SDL_GPUTextureUsageFlags usage) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = format,
        .usage = usage,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

[[nodiscard]] inline SDL_GPUSampler* createHorizonRepeatUClampVSampler(SDL_GPUDevice* device,
                                                                       SDL_GPUFilter filterMode) noexcept {
    SDL_GPUSamplerCreateInfo samplerDescription{};
    samplerDescription.min_filter = filterMode;
    samplerDescription.mag_filter = filterMode;
    samplerDescription.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerDescription.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_REPEAT;
    samplerDescription.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.min_lod = 0.0f;
    samplerDescription.max_lod = 0.0f;
    return SDL_CreateGPUSampler(device, &samplerDescription);
}

inline void releaseHorizonPanoramaResources(SDL_GPUDevice* device, HorizonPanoramaResources& resources) noexcept {
    if (device != nullptr) {
        for (HorizonPanoramaAsyncReadbackSlot& slot : resources.readbackSlots) {
            if (slot.completionFence != nullptr) {
                SDL_ReleaseGPUFence(device, slot.completionFence);
                slot.completionFence = nullptr;
            }
            if (slot.downloadTransferBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(device, slot.downloadTransferBuffer);
                slot.downloadTransferBuffer = nullptr;
            }
        }
    }
    releaseHorizonSamplerIfValid(device, resources.panoramaNearestRepeatClampSampler);
    releaseHorizonSamplerIfValid(device, resources.panoramaLinearRepeatClampSampler);
    releaseHorizonBufferIfValid(device, resources.fallbackVisibilityDepthBuffer);
    releaseHorizonBufferIfValid(device, resources.columnActivePixelCountsBuffer);
    releaseHorizonTextureIfValid(device, resources.fallbackTransmittanceTexture);
    releaseHorizonTextureIfValid(device, resources.radialDistanceTexture);
    releaseHorizonTextureIfValid(device, resources.radianceAndCoverageTexture);
    resources = {};
}

[[nodiscard]] inline bool allocateHorizonPanoramaResources(SDL_GPUDevice* device,
                                                           HorizonPanoramaResources& resourcesOut) noexcept {
    releaseHorizonPanoramaResources(device, resourcesOut);
    constexpr SDL_GPUTextureUsageFlags panoramaTextureUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    resourcesOut.radianceAndCoverageTexture =
        createHorizonPanoramaTexture2d(device, horizonPanoramaRadianceTextureFormat, horizonPanoramaWidthTexels,
                                       horizonPanoramaHeightTexels, panoramaTextureUsage);
    resourcesOut.radialDistanceTexture =
        createHorizonPanoramaTexture2d(device, horizonPanoramaDistanceTextureFormat, horizonPanoramaWidthTexels,
                                       horizonPanoramaHeightTexels, panoramaTextureUsage);
    resourcesOut.fallbackTransmittanceTexture =
        createHorizonPanoramaTexture2d(device, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, 1U, 1U,
                                       SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COLOR_TARGET);

    const SDL_GPUBufferCreateInfo countsBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE,
        .size = columnActiveCountsByteSize,
        .props = 0U,
    };
    resourcesOut.columnActivePixelCountsBuffer = SDL_CreateGPUBuffer(device, &countsBufferDescription);
    const SDL_GPUBufferCreateInfo fallbackDepthDescription{
        .usage = SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ,
        .size = sizeof(std::uint32_t),
        .props = 0U,
    };
    resourcesOut.fallbackVisibilityDepthBuffer = SDL_CreateGPUBuffer(device, &fallbackDepthDescription);
    resourcesOut.panoramaLinearRepeatClampSampler = createHorizonRepeatUClampVSampler(device, SDL_GPU_FILTER_LINEAR);
    resourcesOut.panoramaNearestRepeatClampSampler = createHorizonRepeatUClampVSampler(device, SDL_GPU_FILTER_NEAREST);

    const SDL_GPUTransferBufferCreateInfo downloadBufferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = columnActiveCountsByteSize,
        .props = 0U,
    };
    for (HorizonPanoramaAsyncReadbackSlot& slot : resourcesOut.readbackSlots) {
        slot.downloadTransferBuffer = SDL_CreateGPUTransferBuffer(device, &downloadBufferDescription);
        if (slot.downloadTransferBuffer == nullptr) {
            releaseHorizonPanoramaResources(device, resourcesOut);
            return false;
        }
    }
    if (!resourcesOut.isComplete()) {
        releaseHorizonPanoramaResources(device, resourcesOut);
        return false;
    }

    const std::size_t radianceBytes = static_cast<std::size_t>(horizonPanoramaWidthTexels) *
                                      static_cast<std::size_t>(horizonPanoramaHeightTexels) * 8ULL;
    const std::size_t distanceBytes = static_cast<std::size_t>(horizonPanoramaWidthTexels) *
                                      static_cast<std::size_t>(horizonPanoramaHeightTexels) * 4ULL;
    resourcesOut.allocatedGpuBytes = radianceBytes + distanceBytes + columnActiveCountsByteSize + sizeof(std::uint32_t);
    return true;
}

[[nodiscard]] inline bool initializeHorizonPanoramaFallbackResources(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, const HorizonPanoramaResources& resources) noexcept {
    const SDL_GPUColorTargetInfo clearTransmittanceTarget{
        .texture = resources.fallbackTransmittanceTexture,
        .clear_color = SDL_FColor{1.0f, 1.0f, 1.0f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(commandBuffer, &clearTransmittanceTarget, 1U, nullptr);
    if (clearPass == nullptr) {
        return false;
    }
    SDL_EndGPURenderPass(clearPass);

    const SDL_GPUTransferBufferCreateInfo uploadDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = columnActiveCountsByteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(device, &uploadDescription);
    if (stagingBuffer == nullptr) {
        return false;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(device, stagingBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, stagingBuffer);
        return false;
    }
    std::memset(mappedPointer, 0, columnActiveCountsByteSize);
    SDL_UnmapGPUTransferBuffer(device, stagingBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, stagingBuffer);
        return false;
    }
    const SDL_GPUTransferBufferLocation zeroSource{stagingBuffer, 0U};
    const SDL_GPUBufferRegion depthDestination{resources.fallbackVisibilityDepthBuffer, 0U, sizeof(std::uint32_t)};
    const SDL_GPUBufferRegion countsDestination{resources.columnActivePixelCountsBuffer, 0U,
                                                columnActiveCountsByteSize};
    SDL_UploadToGPUBuffer(copyPass, &zeroSource, &depthDestination, false);
    SDL_UploadToGPUBuffer(copyPass, &zeroSource, &countsDestination, false);
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(device, stagingBuffer);
    return true;
}

} // namespace derivean::render::horizonPanorama::detail
