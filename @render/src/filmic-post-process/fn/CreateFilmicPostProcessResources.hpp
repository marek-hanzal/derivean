#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "filmic-post-process/schema/FilmicPostProcessUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <optional>

namespace derivean::render::filmicPostProcess {

[[nodiscard]] inline std::uint32_t computeFilmicDispatchGroupCount(std::uint32_t extentPixels,
                                                                   std::uint32_t groupSize) noexcept {
    return (extentPixels + groupSize - 1U) / groupSize;
}

[[nodiscard]] inline glm::vec4 computeFilmicActiveViewportCoordinateBounds(
    std::uint32_t sceneWidthPixels, std::uint32_t sceneHeightPixels, const std::optional<SDL_Rect>& viewport) noexcept {
    if (sceneWidthPixels == 0U || sceneHeightPixels == 0U) {
        return {0.0f, 0.0f, 1.0f, 1.0f};
    }
    const float inverseSceneWidth = 1.0f / static_cast<float>(sceneWidthPixels);
    const float inverseSceneHeight = 1.0f / static_cast<float>(sceneHeightPixels);
    const bool hasCustomViewport = viewport && viewport->w > 0 && viewport->h > 0;
    const std::uint32_t originX = hasCustomViewport ? static_cast<std::uint32_t>(std::max(viewport->x, 0)) : 0U;
    const std::uint32_t originY = hasCustomViewport ? static_cast<std::uint32_t>(std::max(viewport->y, 0)) : 0U;
    const std::uint32_t extentWidth = hasCustomViewport ? static_cast<std::uint32_t>(viewport->w) : sceneWidthPixels;
    const std::uint32_t extentHeight = hasCustomViewport ? static_cast<std::uint32_t>(viewport->h) : sceneHeightPixels;
    const std::uint32_t clampedOriginX = std::min(originX, sceneWidthPixels - 1U);
    const std::uint32_t clampedOriginY = std::min(originY, sceneHeightPixels - 1U);
    const std::uint32_t maximumPixelX =
        std::min(clampedOriginX + std::max(extentWidth, 1U) - 1U, sceneWidthPixels - 1U);
    const std::uint32_t maximumPixelY =
        std::min(clampedOriginY + std::max(extentHeight, 1U) - 1U, sceneHeightPixels - 1U);
    return {
        (static_cast<float>(clampedOriginX) + 0.5f) * inverseSceneWidth,
        (static_cast<float>(clampedOriginY) + 0.5f) * inverseSceneHeight,
        (static_cast<float>(maximumPixelX) + 0.5f) * inverseSceneWidth,
        (static_cast<float>(maximumPixelY) + 0.5f) * inverseSceneHeight,
    };
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* buildFilmicCompositePipeline(const device::GraphicsDevice& graphicsDevice,
                                                                           SDL_GPUDevice* gpuDevice,
                                                                           SDL_GPUTextureFormat targetFormat) {
    const auto releaseShader = [gpuDevice](SDL_GPUShader* shader) {
        SDL_ReleaseGPUShader(gpuDevice, shader);
    };
    const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
        graphicsDevice.createEmbeddedShader({
            .resourcePath = "shader/filmic-post-process/FullscreenTriangle.vert",
            .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            .uniformBufferCount = 0U,
        }),
        releaseShader);
    const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
        graphicsDevice.createEmbeddedShader({
            .resourcePath = "shader/filmic-post-process/FilmicComposite.frag",
            .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
            .samplerCount = 5U,
            .storageBufferCount = 1U,
            .uniformBufferCount = 1U,
        }),
        releaseShader);
    if (!vertexShader || !fragmentShader) {
        return nullptr;
    }

    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = targetFormat;

    SDL_GPUGraphicsPipelineCreateInfo pipelineInformation{};
    pipelineInformation.vertex_shader = vertexShader.get();
    pipelineInformation.fragment_shader = fragmentShader.get();
    pipelineInformation.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineInformation.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipelineInformation.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipelineInformation.target_info.num_color_targets = 1U;
    pipelineInformation.target_info.color_target_descriptions = &colorTarget;
    pipelineInformation.target_info.has_depth_stencil_target = false;
    return SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineInformation);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* buildDualKawaseUpsamplePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat mipFormat) {
    const auto releaseShader = [gpuDevice](SDL_GPUShader* shader) {
        SDL_ReleaseGPUShader(gpuDevice, shader);
    };
    const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
        graphicsDevice.createEmbeddedShader({
            .resourcePath = "shader/filmic-post-process/FullscreenTriangle.vert",
            .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            .uniformBufferCount = 0U,
        }),
        releaseShader);
    const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
        graphicsDevice.createEmbeddedShader({
            .resourcePath = "shader/filmic-post-process/DualKawaseUpsample.frag",
            .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
            .samplerCount = 1U,
            .uniformBufferCount = 1U,
        }),
        releaseShader);
    if (!vertexShader || !fragmentShader) {
        return nullptr;
    }

    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = mipFormat;
    colorTarget.blend_state.enable_blend = true;
    colorTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    colorTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    colorTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    colorTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    colorTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    colorTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;
    colorTarget.blend_state.color_write_mask =
        SDL_GPU_COLORCOMPONENT_R | SDL_GPU_COLORCOMPONENT_G | SDL_GPU_COLORCOMPONENT_B | SDL_GPU_COLORCOMPONENT_A;

    SDL_GPUGraphicsPipelineCreateInfo pipelineInformation{};
    pipelineInformation.vertex_shader = vertexShader.get();
    pipelineInformation.fragment_shader = fragmentShader.get();
    pipelineInformation.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineInformation.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipelineInformation.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipelineInformation.target_info.num_color_targets = 1U;
    pipelineInformation.target_info.color_target_descriptions = &colorTarget;
    pipelineInformation.target_info.has_depth_stencil_target = false;
    return SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineInformation);
}

[[nodiscard]] inline SDL_GPUTexture* createFilmicTexture2d(SDL_GPUDevice* gpuDevice, std::uint32_t widthPixels,
                                                           std::uint32_t heightPixels, SDL_GPUTextureFormat format,
                                                           SDL_GPUTextureUsageFlags usageFlags) {
    const SDL_GPUTextureCreateInfo textureInformation{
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
    return SDL_CreateGPUTexture(gpuDevice, &textureInformation);
}

[[nodiscard]] inline SDL_GPUTexture* createFilmicSceneColorTexture(SDL_GPUDevice* gpuDevice, std::uint32_t widthPixels,
                                                                   std::uint32_t heightPixels,
                                                                   bool* supportsComputeStorageWriteOut = nullptr) {
    constexpr SDL_GPUTextureUsageFlags aliasedUsageFlags =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    const bool supportsComputeWrite =
        SDL_GPUTextureSupportsFormat(gpuDevice, hdrSceneTextureFormat, SDL_GPU_TEXTURETYPE_2D, aliasedUsageFlags);
    if (supportsComputeStorageWriteOut != nullptr) {
        *supportsComputeStorageWriteOut = supportsComputeWrite;
    }
    const SDL_GPUTextureUsageFlags resolvedUsageFlags =
        supportsComputeWrite ? aliasedUsageFlags : (SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER);
    return createFilmicTexture2d(gpuDevice, widthPixels, heightPixels, hdrSceneTextureFormat, resolvedUsageFlags);
}

[[nodiscard]] inline SDL_GPUTexture* createDualKawaseBloomMipTexture(SDL_GPUDevice* gpuDevice,
                                                                     std::uint32_t widthPixels,
                                                                     std::uint32_t heightPixels) {
    constexpr SDL_GPUTextureUsageFlags mipUsageFlags =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_TEXTUREUSAGE_COLOR_TARGET;
    return createFilmicTexture2d(gpuDevice, widthPixels, heightPixels, hdrSceneTextureFormat, mipUsageFlags);
}

[[nodiscard]] inline SDL_GPUTexture* createAgxDisplayLookupTexture3d(SDL_GPUDevice* gpuDevice) {
    const SDL_GPUTextureCreateInfo textureInformation{
        .type = SDL_GPU_TEXTURETYPE_3D,
        .format = hdrSceneTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE,
        .width = agxDisplayLookupDimension,
        .height = agxDisplayLookupDimension,
        .layer_count_or_depth = agxDisplayLookupDimension,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(gpuDevice, &textureInformation);
}

[[nodiscard]] inline SDL_GPUBuffer* createFilmicStorageBuffer(SDL_GPUDevice* gpuDevice, std::uint32_t byteSize,
                                                              SDL_GPUBufferUsageFlags usageFlags) {
    const SDL_GPUBufferCreateInfo bufferInformation{
        .usage = usageFlags,
        .size = byteSize,
        .props = 0U,
    };
    return SDL_CreateGPUBuffer(gpuDevice, &bufferInformation);
}

[[nodiscard]] inline SDL_GPUTransferBuffer* createFilmicInitializationTransferBuffer(SDL_GPUDevice* gpuDevice) {
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = static_cast<std::uint32_t>(luminanceHistogramBinCount * sizeof(std::uint32_t) +
                                           sizeof(EyeAdaptationStateRecord)),
        .props = 0U,
    };
    return SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
}

} // namespace derivean::render::filmicPostProcess
