#pragma once

#include "aurora-airglow/constant/AuroraAirglowConstants.hpp"
#include "filmic-post-process/constant/BlueNoiseDitherTable.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <cstring>

namespace derivean::render::auroraAirglow::detail {

[[nodiscard]] inline SDL_GPUTexture* createComputeSampledRadianceTexture(SDL_GPUDevice* device,
                                                                         std::uint32_t widthPixels,
                                                                         std::uint32_t heightPixels) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = auroraRadianceTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

[[nodiscard]] inline bool uploadZeroedStorageBuffer(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                    SDL_GPUBuffer* targetBuffer, std::uint32_t byteSize) noexcept {
    const SDL_GPUTransferBufferCreateInfo transferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferDescription);
    if (transferBuffer == nullptr) {
        return false;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    std::memset(mappedPointer, 0, byteSize);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{transferBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{targetBuffer, 0U, byteSize};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return true;
}

[[nodiscard]] inline bool uploadBlueNoiseTexture(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                 SDL_GPUTexture* targetTexture) noexcept {
    const auto byteSize = static_cast<std::uint32_t>(filmicPostProcess::blueNoiseDitherRgba8Pixels.size());
    const SDL_GPUTransferBufferCreateInfo transferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(device, &transferDescription);
    if (transferBuffer == nullptr) {
        return false;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(device, transferBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    std::memcpy(mappedPointer, filmicPostProcess::blueNoiseDitherRgba8Pixels.data(), byteSize);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
        return false;
    }
    const SDL_GPUTextureTransferInfo sourceInfo{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = filmicPostProcess::blueNoiseDitherDimension,
        .rows_per_layer = filmicPostProcess::blueNoiseDitherDimension,
    };
    const SDL_GPUTextureRegion destinationRegion{
        .texture = targetTexture,
        .mip_level = 0U,
        .layer = 0U,
        .x = 0U,
        .y = 0U,
        .z = 0U,
        .w = filmicPostProcess::blueNoiseDitherDimension,
        .h = filmicPostProcess::blueNoiseDitherDimension,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(copyPass, &sourceInfo, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    SDL_ReleaseGPUTransferBuffer(device, transferBuffer);
    return true;
}

} // namespace derivean::render::auroraAirglow::detail
