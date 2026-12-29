#include "archetype-fluid/fn/ArchetypeFluidResourceHelpers.hpp"

#include <array>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::archetypeFluid {

SDL_GPUSampler* createNearestClampFluidSampler(SDL_GPUDevice* device) noexcept {
    SDL_GPUSamplerCreateInfo samplerDescription{};
    samplerDescription.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerDescription.mag_filter = SDL_GPU_FILTER_NEAREST;
    samplerDescription.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerDescription.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    return SDL_CreateGPUSampler(device, &samplerDescription);
}

SDL_GPUTexture* createFluidTexture2d(SDL_GPUDevice* device, std::uint32_t widthPixels, std::uint32_t heightPixels,
                                     SDL_GPUTextureFormat format, SDL_GPUTextureUsageFlags usageFlags) noexcept {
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

SDL_GPUTexture* createFallbackFluidTexture2dArray(SDL_GPUDevice* device, SDL_GPUTextureFormat format) noexcept {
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

SDL_GPUTexture* createFallbackFluidTexture3d(SDL_GPUDevice* device, SDL_GPUTextureFormat format) noexcept {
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

void releaseFluidTextureIfValid(SDL_GPUDevice* device, SDL_GPUTexture*& texture) noexcept {
    if (device != nullptr && texture != nullptr) {
        SDL_ReleaseGPUTexture(device, texture);
    }
    texture = nullptr;
}

bool clearSinglePixelFluidFallbackTexture(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* texture,
                                          float clearValue) noexcept {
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

bool downsampleOpaqueSceneForTranslucentFluid(SDL_GPUCommandBuffer* commandBuffer,
                                              SDL_GPUGraphicsPipeline* downsamplePipeline, SDL_GPUTexture* colorSource,
                                              SDL_GPUTexture* colorDestination, SDL_GPUTexture* depthSource,
                                              SDL_GPUTexture* depthDestination, SDL_GPUSampler* linearClampSampler,
                                              SDL_GPUSampler* nearestClampSampler) noexcept {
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
    SDL_DrawGPUPrimitives(downsamplePass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(downsamplePass);
    return true;
}

ArchetypeTranslucentFluidPassUniforms buildTranslucentFluidPassUniforms(
    std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, bool hasOpaqueSceneCopies, const SDL_Rect* viewport) noexcept {
    const bool hasCustomViewport = viewport != nullptr && viewport->w > 0 && viewport->h > 0;
    const glm::vec3 rawLookDirection = glm::vec3{explorerView.look};
    const float lookLength = glm::length(rawLookDirection);
    const glm::vec3 lookUnit = lookLength > 1.0e-5f ? (rawLookDirection / lookLength) : glm::vec3{0.0f, 0.0f, -1.0f};
    const std::uint32_t viewportWidthPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->w) : targetWidthPixels;
    const std::uint32_t viewportHeightPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->h) : targetHeightPixels;
    return ArchetypeTranslucentFluidPassUniforms{
        .viewportOriginAndInverseDepthSize =
            {
                hasCustomViewport ? static_cast<float>(viewport->x) : 0.0f,
                hasCustomViewport ? static_cast<float>(viewport->y) : 0.0f,
                targetWidthPixels > 0U ? (1.0f / static_cast<float>(targetWidthPixels)) : 0.0f,
                targetHeightPixels > 0U ? (1.0f / static_cast<float>(targetHeightPixels)) : 0.0f,
            },
        .projectionNearFarAndOutputFlags =
            {
                nearPlaneMeters,
                farPlaneMeters,
                useLinearHdrPipeline ? 1.0f : 0.0f,
                hasOpaqueSceneCopies ? 1.0f : 0.0f,
            },
        .cameraLookChartAndReserved = {lookUnit, 0.0f},
        .viewportSizeAndOffsets = {0U, viewportWidthPixels, viewportHeightPixels, 0U},
    };
}

void applyFluidPassViewport(SDL_GPURenderPass* renderPass, const SDL_Rect* viewport) noexcept {
    if (renderPass == nullptr || viewport == nullptr || viewport->w <= 0 || viewport->h <= 0) {
        return;
    }
    const SDL_GPUViewport gpuViewport{static_cast<float>(viewport->x),
                                      static_cast<float>(viewport->y),
                                      static_cast<float>(viewport->w),
                                      static_cast<float>(viewport->h),
                                      0.0f,
                                      1.0f};
    SDL_SetGPUViewport(renderPass, &gpuViewport);
    SDL_SetGPUScissor(renderPass, viewport);
}

} // namespace derivean::render::archetypeFluid
