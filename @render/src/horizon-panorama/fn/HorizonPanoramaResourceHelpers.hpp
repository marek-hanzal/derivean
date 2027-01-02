#pragma once

#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "horizon-panorama/schema/HorizonPanoramaResources.hpp"
#include "unified-memory/fn/UploadUnifiedResourcesHelpers.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstring>
#include <utility>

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
    releaseHorizonTextureIfValid(device, resources.fallbackCloudNoiseTexture);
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
    const SDL_GPUTextureCreateInfo fallbackCloudNoiseDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = 1U,
        .height = 1U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    resourcesOut.fallbackCloudNoiseTexture = SDL_CreateGPUTexture(device, &fallbackCloudNoiseDescription);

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

    const SDL_GPUTransferBufferCreateInfo cloudNoiseTransferInfo{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = 4U,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* cloudNoiseTransfer = SDL_CreateGPUTransferBuffer(device, &cloudNoiseTransferInfo);
    if (cloudNoiseTransfer == nullptr) {
        return false;
    }
    if (void* mapped = SDL_MapGPUTransferBuffer(device, cloudNoiseTransfer, false); mapped != nullptr) {
        const std::array<std::uint8_t, 4U> neutralTexel{{128U, 128U, 128U, 128U}};
        std::memcpy(mapped, neutralTexel.data(), neutralTexel.size());
        SDL_UnmapGPUTransferBuffer(device, cloudNoiseTransfer);
    } else {
        SDL_ReleaseGPUTransferBuffer(device, cloudNoiseTransfer);
        return false;
    }
    SDL_GPUCopyPass* cloudNoiseCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (cloudNoiseCopyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, cloudNoiseTransfer);
        return false;
    }
    const SDL_GPUTextureTransferInfo cloudNoiseSource{
        .transfer_buffer = cloudNoiseTransfer, .offset = 0U, .pixels_per_row = 1U, .rows_per_layer = 1U};
    const SDL_GPUTextureRegion cloudNoiseDestination{.texture = resources.fallbackCloudNoiseTexture,
                                                     .mip_level = 0U,
                                                     .layer = 0U,
                                                     .x = 0U,
                                                     .y = 0U,
                                                     .z = 0U,
                                                     .w = 1U,
                                                     .h = 1U,
                                                     .d = 1U};
    SDL_UploadToGPUTexture(cloudNoiseCopyPass, &cloudNoiseSource, &cloudNoiseDestination, false);
    SDL_EndGPUCopyPass(cloudNoiseCopyPass);
    SDL_ReleaseGPUTransferBuffer(device, cloudNoiseTransfer);

    const std::array<std::pair<SDL_GPUBuffer*, std::uint32_t>, 2U> zeroBuffers{{
        {resources.fallbackVisibilityDepthBuffer, static_cast<std::uint32_t>(sizeof(std::uint32_t))},
        {resources.columnActivePixelCountsBuffer, columnActiveCountsByteSize},
    }};
    return unifiedMemory::zeroFillBuffersViaUnifiedRingOrStaged(device, commandBuffer, zeroBuffers);
}

} // namespace derivean::render::horizonPanorama::detail
