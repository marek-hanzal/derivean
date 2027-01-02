#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::render::temporalSuperResolution {

struct TemporalSuperResolutionPipelineSet {
    SDL_GPUComputePipeline* motionVectorsPipeline = nullptr;
    SDL_GPUComputePipeline* resolveHistoryPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return motionVectorsPipeline != nullptr && resolveHistoryPipeline != nullptr;
    }
};

[[nodiscard]] inline TemporalSuperResolutionPipelineSet acquireTemporalSuperResolutionComputePipelines(
    const device::GraphicsDevice& graphicsDevice) {
    TemporalSuperResolutionPipelineSet pipelines{};
    pipelines.motionVectorsPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/temporal-super-resolution/GenerateTemporalSuperResolutionMotionVectors.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = temporalSuperResolutionComputeThreadGroupSize,
        .threadCountY = temporalSuperResolutionComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 2U,
    });
    pipelines.resolveHistoryPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/temporal-super-resolution/ResolveTemporalSuperResolution.comp",
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = temporalSuperResolutionComputeThreadGroupSize,
        .threadCountY = temporalSuperResolutionComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 3U,
    });
    return pipelines;
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireTemporalSuperResolutionSharpeningPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat destinationFormat) {
    if (destinationFormat == SDL_GPU_TEXTUREFORMAT_INVALID) {
        return nullptr;
    }
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "temporal-super-resolution-rcas", destinationFormat,
        [&graphicsDevice, destinationFormat](SDL_GPUDevice* gpuDevice) -> SDL_GPUGraphicsPipeline* {
            const auto releaseShader = [gpuDevice](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(gpuDevice, shaderHandle);
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader({
                    .resourcePath = "shader/temporal-super-resolution/TemporalSuperResolutionFullscreen.vert",
                    .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                    .uniformBufferCount = 0U,
                }),
                releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader({
                    .resourcePath = "shader/temporal-super-resolution/ApplyTemporalSuperResolutionRcas.frag",
                    .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                    .samplerCount = 1U,
                    .uniformBufferCount = 1U,
                }),
                releaseShader);
            if (!vertexShader || !fragmentShader) {
                return nullptr;
            }
            SDL_GPUColorTargetDescription colorTargetDescription{};
            colorTargetDescription.format = destinationFormat;

            SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
            pipelineDescription.vertex_shader = vertexShader.get();
            pipelineDescription.fragment_shader = fragmentShader.get();
            pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            pipelineDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            pipelineDescription.target_info.num_color_targets = 1U;
            pipelineDescription.target_info.color_target_descriptions = &colorTargetDescription;
            pipelineDescription.target_info.has_depth_stencil_target = false;
            return SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineDescription);
        });
}

} // namespace derivean::render::temporalSuperResolution
