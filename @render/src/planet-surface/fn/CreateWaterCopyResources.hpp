#pragma once

#include "device/fn/GpuCommandCounters.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>

namespace derivean::render::world {

[[nodiscard]] inline SDL_GPUSampler* createNearestClampWaterSampler(SDL_GPUDevice* device) noexcept {
    SDL_GPUSamplerCreateInfo samplerDescription{};
    samplerDescription.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerDescription.mag_filter = SDL_GPU_FILTER_NEAREST;
    samplerDescription.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerDescription.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    return SDL_CreateGPUSampler(device, &samplerDescription);
}

[[nodiscard]] inline SDL_GPUTexture* createWaterPassTexture2d(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                              std::uint32_t heightPixels, SDL_GPUTextureFormat format,
                                                              SDL_GPUTextureUsageFlags usageFlags) noexcept {
    const SDL_GPUTextureCreateInfo textureDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = format,
        .usage = usageFlags,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(device, &textureDescription);
}

inline void releaseWaterPassTextureIfValid(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

[[nodiscard]] inline bool clearSinglePixelFallbackTexture(SDL_GPUCommandBuffer* commandBuffer,
                                                          SDL_GPUTexture* texture) noexcept {
    const SDL_GPUColorTargetInfo targetInformation{
        .texture = texture,
        .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f},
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

// Downsamples opaque scene linear HDR color and reversed-Z depth to half-resolution sampled textures in a single
// 2-target MRT fullscreen render pass (zero full-res color copy pass and 4x less water-refraction memory bandwidth).
[[nodiscard]] inline bool downsampleOpaqueSceneColorAndDepth(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUGraphicsPipeline* downsamplePipeline, SDL_GPUTexture* colorSource,
    SDL_GPUTexture* colorDestination, SDL_GPUTexture* depthSource, SDL_GPUTexture* depthDestination,
    SDL_GPUSampler* linearClampSampler, SDL_GPUSampler* nearestClampSampler) noexcept {
    const std::array<SDL_GPUColorTargetInfo, 2U> targetInformations{{
        {.texture = colorDestination, .load_op = SDL_GPU_LOADOP_DONT_CARE, .store_op = SDL_GPU_STOREOP_STORE},
        {.texture = depthDestination, .load_op = SDL_GPU_LOADOP_DONT_CARE, .store_op = SDL_GPU_STOREOP_STORE},
    }};
    SDL_GPURenderPass* downsamplePass = SDL_BeginGPURenderPass(
        commandBuffer, targetInformations.data(), static_cast<std::uint32_t>(targetInformations.size()), nullptr);
    if (downsamplePass == nullptr) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(downsamplePass, downsamplePipeline);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> sourceBindings{{
        {colorSource, linearClampSampler},
        {depthSource, nearestClampSampler},
    }};
    SDL_BindGPUFragmentSamplers(downsamplePass, 0U, sourceBindings.data(),
                                static_cast<std::uint32_t>(sourceBindings.size()));
    device::drawGpuPrimitives(downsamplePass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(downsamplePass);
    return true;
}

} // namespace derivean::render::world
