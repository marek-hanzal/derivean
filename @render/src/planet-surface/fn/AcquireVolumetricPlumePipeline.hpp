#pragma once

#include "device/service/GraphicsDevice.hpp"

#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::render::world {

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVolumetricPlumePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    const auto colorFormat =
        requestedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? requestedColorFormat : graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "planet-surface-volumetric-plumes", colorFormat, [&, colorFormat](SDL_GPUDevice* gpuDevice) {
            const auto release = [gpuDevice](SDL_GPUShader* shader) {
                SDL_ReleaseGPUShader(gpuDevice, shader);
            };
            const std::unique_ptr<SDL_GPUShader, decltype(release)> vertex(
                graphicsDevice.createEmbeddedShader({
                    .resourcePath = "shader/planet-surface/VolumetricPlume.vert",
                    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                    .storageBufferCount = 0U,
                    .uniformBufferCount = 2U,
                }),
                release);
            const std::unique_ptr<SDL_GPUShader, decltype(release)> fragment(
                graphicsDevice.createEmbeddedShader({
                    .resourcePath = "shader/planet-surface/VolumetricPlume.frag",
                    .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                    .samplerCount = 1U,
                    .storageBufferCount = 1U,
                    .uniformBufferCount = 1U,
                }),
                release);
            if (!vertex || !fragment) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }

            SDL_GPUColorTargetDescription colorTarget{};
            colorTarget.format = colorFormat;
            colorTarget.blend_state.enable_blend = true;
            colorTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
            colorTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

            SDL_GPUGraphicsPipelineCreateInfo pipeline{};
            pipeline.vertex_shader = vertex.get();
            pipeline.fragment_shader = fragment.get();
            pipeline.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipeline.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            pipeline.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_FRONT;
            pipeline.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
            pipeline.target_info.color_target_descriptions = &colorTarget;
            pipeline.target_info.num_color_targets = 1U;
            pipeline.target_info.has_depth_stencil_target = false;
            return SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipeline);
        });
}

} // namespace derivean::render::world
