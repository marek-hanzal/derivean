#pragma once

#include <SDL3/SDL_gpu.h>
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

[[nodiscard]] inline bool recordOpaqueDepthCopyPass(SDL_GPUCommandBuffer* commandBuffer,
                                                    SDL_GPUGraphicsPipeline* depthCopyPipeline,
                                                    SDL_GPUTexture* depthSourceTexture,
                                                    SDL_GPUTexture* depthDestinationTexture,
                                                    SDL_GPUSampler* nearestClampSampler) noexcept {
    const SDL_GPUColorTargetInfo depthCopyTargetInformation{
        .texture = depthDestinationTexture,
        .load_op = SDL_GPU_LOADOP_DONT_CARE,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* copyRenderPass = SDL_BeginGPURenderPass(commandBuffer, &depthCopyTargetInformation, 1U, nullptr);
    if (copyRenderPass == nullptr) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(copyRenderPass, depthCopyPipeline);
    const SDL_GPUTextureSamplerBinding sourceBinding{depthSourceTexture, nearestClampSampler};
    SDL_BindGPUFragmentSamplers(copyRenderPass, 0U, &sourceBinding, 1U);
    SDL_DrawGPUPrimitives(copyRenderPass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(copyRenderPass);
    return true;
}

// Copies opaque scene color & depth into sampled textures via a copy pass (color) + R32_FLOAT render pass (depth).
[[nodiscard]] inline bool copyOpaqueSceneColorAndDepth(SDL_GPUCommandBuffer* commandBuffer,
                                                       SDL_GPUGraphicsPipeline* depthCopyPipeline,
                                                       SDL_GPUTexture* colorSource, SDL_GPUTexture* colorDestination,
                                                       SDL_GPUTexture* depthSource, SDL_GPUTexture* depthDestination,
                                                       SDL_GPUSampler* nearestClampSampler, std::uint32_t widthPixels,
                                                       std::uint32_t heightPixels) noexcept {
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTextureLocation colorSourceLocation{.texture = colorSource};
    const SDL_GPUTextureLocation colorDestinationLocation{.texture = colorDestination};
    SDL_CopyGPUTextureToTexture(copyPass, &colorSourceLocation, &colorDestinationLocation, widthPixels, heightPixels,
                                1U, true);
    SDL_EndGPUCopyPass(copyPass);
    return recordOpaqueDepthCopyPass(commandBuffer, depthCopyPipeline, depthSource, depthDestination,
                                     nearestClampSampler);
}

} // namespace derivean::render::world
