#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <memory>
#include <string_view>

namespace derivean::render::world {

[[nodiscard]] inline SDL_GPUGraphicsPipeline* buildHdrBloomFullscreenPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUDevice* gpuDevice, std::string_view fragmentShaderPath,
    std::uint32_t samplerCount, SDL_GPUTextureFormat targetFormat, bool additiveBlend) {
    const auto releaseShader = [gpuDevice](SDL_GPUShader* shader) {
        SDL_ReleaseGPUShader(gpuDevice, shader);
    };
    const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
        graphicsDevice.createEmbeddedShader({
            .resourcePath = "shader/hdr-bloom/HdrBloomFullscreen.vert",
            .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            .uniformBufferCount = 0U,
        }),
        releaseShader);
    const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
        graphicsDevice.createEmbeddedShader({
            .resourcePath = fragmentShaderPath,
            .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
            .samplerCount = samplerCount,
            .uniformBufferCount = 1U,
        }),
        releaseShader);
    if (!vertexShader || !fragmentShader) {
        return nullptr;
    }

    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = targetFormat;
    if (additiveBlend) {
        colorTarget.blend_state.enable_blend = true;
        colorTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        colorTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        colorTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
        colorTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        colorTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO;
        colorTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;
    }

    SDL_GPUGraphicsPipelineCreateInfo pipelineInfo{};
    pipelineInfo.vertex_shader = vertexShader.get();
    pipelineInfo.fragment_shader = fragmentShader.get();
    pipelineInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipelineInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipelineInfo.target_info.num_color_targets = 1U;
    pipelineInfo.target_info.color_target_descriptions = &colorTarget;
    pipelineInfo.target_info.has_depth_stencil_target = false;
    return SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineInfo);
}

[[nodiscard]] inline SDL_GPUTexture* createHdrBloomColorTexture(SDL_GPUDevice* gpuDevice, std::uint32_t widthPixels,
                                                                std::uint32_t heightPixels) {
    const SDL_GPUTextureCreateInfo textureInfo{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = hdrSceneTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    return SDL_CreateGPUTexture(gpuDevice, &textureInfo);
}

} // namespace derivean::render::world
