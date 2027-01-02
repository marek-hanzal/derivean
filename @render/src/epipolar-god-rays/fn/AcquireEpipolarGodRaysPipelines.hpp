#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "epipolar-god-rays/constant/EpipolarGodRaysConstants.hpp"
#include "epipolar-god-rays/schema/EpipolarGodRaysResources.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::epipolarGodRays {

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireEpipolarGodRaysCompositePipeline(
    const device::GraphicsDevice& graphicsDevice, engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier,
    SDL_GPUTextureFormat colorTargetFormat) {
    const SDL_GPUTextureFormat resolvedColorFormat =
        colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? colorTargetFormat : graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        cacheIdentifier, resolvedColorFormat, [&, resolvedColorFormat](SDL_GPUDevice* deviceHandle) {
            SDL_GPUShader* const vertexShader = graphicsDevice.createEmbeddedShader({
                .resourcePath = "shader/filmic-post-process/FullscreenTriangle.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .uniformBufferCount = 0U,
            });
            SDL_GPUShader* const fragmentShader = graphicsDevice.createEmbeddedShader({
                .resourcePath = "shader/epipolar-god-rays/CompositeEpipolarGodRays.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 2U,
                .storageBufferCount = 1U,
                .uniformBufferCount = 3U,
            });
            SDL_GPUGraphicsPipeline* compiledPipeline = nullptr;
            if (vertexShader != nullptr && fragmentShader != nullptr) {
                const SDL_GPUColorTargetBlendState additiveBlendState{
                    .src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
                    .dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
                    .color_blend_op = SDL_GPU_BLENDOP_ADD,
                    .src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ZERO,
                    .dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE,
                    .alpha_blend_op = SDL_GPU_BLENDOP_ADD,
                    .color_write_mask = SDL_GPU_COLORCOMPONENT_R | SDL_GPU_COLORCOMPONENT_G | SDL_GPU_COLORCOMPONENT_B,
                    .enable_blend = true,
                    .enable_color_write_mask = true,
                };
                const SDL_GPUColorTargetDescription colorTargetDescription{
                    .format = resolvedColorFormat,
                    .blend_state = additiveBlendState,
                };
                SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
                pipelineDescription.vertex_shader = vertexShader;
                pipelineDescription.fragment_shader = fragmentShader;
                pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
                pipelineDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
                pipelineDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
                pipelineDescription.target_info.num_color_targets = 1U;
                pipelineDescription.target_info.color_target_descriptions = &colorTargetDescription;
                pipelineDescription.target_info.has_depth_stencil_target = false;
                compiledPipeline = SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
            }
            if (fragmentShader != nullptr) {
                SDL_ReleaseGPUShader(deviceHandle, fragmentShader);
            }
            if (vertexShader != nullptr) {
                SDL_ReleaseGPUShader(deviceHandle, vertexShader);
            }
            return compiledPipeline;
        });
}

[[nodiscard]] inline EpipolarGodRaysPipelineSet acquireEpipolarGodRaysPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    EpipolarGodRaysPipelineSet pipelines{};
    pipelines.buildSlicesPipeline =
        graphicsDevice.acquireCachedComputePipeline(epipolarBuildSlicesPipelineSpecification);
    pipelines.raymarchScatteringPipeline =
        graphicsDevice.acquireCachedComputePipeline(epipolarRaymarchScatteringPipelineSpecification);
    pipelines.interpolateScatteringPipeline =
        graphicsDevice.acquireCachedComputePipeline(epipolarInterpolateScatteringPipelineSpecification);
    pipelines.compositeFallbackColorFormat = graphicsDevice.swapchainFormat();
    pipelines.compositeHdrPipeline = acquireEpipolarGodRaysCompositePipeline(
        graphicsDevice, epipolarCompositePipelineCacheIdentifier, filmicPostProcess::hdrSceneTextureFormat);
    pipelines.compositeSdrPipeline = acquireEpipolarGodRaysCompositePipeline(
        graphicsDevice, epipolarCompositePipelineCacheIdentifier, pipelines.compositeFallbackColorFormat);
    return pipelines;
}

} // namespace derivean::render::epipolarGodRays
