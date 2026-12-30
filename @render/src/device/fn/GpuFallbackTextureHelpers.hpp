#pragma once

#include <SDL3/SDL_gpu.h>
#include <cstdint>

namespace derivean::render::device {

inline constexpr SDL_GPUTextureFormat fallbackHdrColorTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;

[[nodiscard]] inline SDL_GPUTexture* createTexture2d(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                     std::uint32_t heightPixels, SDL_GPUTextureFormat format,
                                                     SDL_GPUTextureUsageFlags usageFlags,
                                                     std::uint32_t mipLevelCount = 1U) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U) {
        return nullptr;
    }
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = format,
        .usage = usageFlags,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = mipLevelCount,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

[[nodiscard]] inline SDL_GPUTexture* createFallbackTexture2dArray(SDL_GPUDevice* device,
                                                                  SDL_GPUTextureFormat format) noexcept {
    if (device == nullptr) {
        return nullptr;
    }
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D_ARRAY,
        .format = format,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = 1U,
        .height = 1U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

[[nodiscard]] inline SDL_GPUTexture* createFallbackTexture3d(SDL_GPUDevice* device,
                                                             SDL_GPUTextureFormat format) noexcept {
    if (device == nullptr) {
        return nullptr;
    }
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = format,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = 1U,
        .height = 1U,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

inline void releaseTextureIfValid(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

[[nodiscard]] inline bool clearSinglePixelFallbackTexture(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* texture,
                                                          float clearValue = 0.0f) noexcept {
    if (commandBuffer == nullptr || texture == nullptr) {
        return false;
    }
    const SDL_GPUColorTargetInfo targetInformation{
        .texture = texture,
        .clear_color = SDL_FColor{clearValue, clearValue, clearValue, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(commandBuffer, &targetInformation, 1U, nullptr);
    if (clearPass == nullptr) {
        return false;
    }
    SDL_EndGPURenderPass(clearPass);
    return true;
}

} // namespace derivean::render::device
