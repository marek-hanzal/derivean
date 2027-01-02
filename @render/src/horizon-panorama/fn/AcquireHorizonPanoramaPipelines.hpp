#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "horizon-panorama/constant/HorizonPanoramaConstants.hpp"
#include "horizon-panorama/schema/HorizonPanoramaResources.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::render::horizonPanorama {

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireHorizonPanoramaCompositePipeline(
    const device::GraphicsDevice& graphicsDevice, engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier,
    SDL_GPUTextureFormat colorTargetFormat) {
    const SDL_GPUTextureFormat resolvedColorFormat =
        colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? colorTargetFormat : graphicsDevice.swapchainFormat();
    return graphicsDevice.acquireCachedGraphicsPipeline(
        cacheIdentifier, resolvedColorFormat, [&, resolvedColorFormat](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            const device::ShaderLoadSpecification vertexSpecification{
                .resourcePath = "shader/visibility-buffer/DeferredFullscreen.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .uniformBufferCount = 1U,
            };
            const device::ShaderLoadSpecification fragmentSpecification{
                .resourcePath = "shader/horizon-panorama/CompositeHorizonPanorama.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 2U,
                .storageBufferCount = 1U,
                .uniformBufferCount = 2U,
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }

            SDL_GPUColorTargetDescription colorTargetDescription{};
            colorTargetDescription.format = resolvedColorFormat;
            colorTargetDescription.blend_state.enable_blend = true;
            colorTargetDescription.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
            colorTargetDescription.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTargetDescription.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
            colorTargetDescription.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTargetDescription.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTargetDescription.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

            const SDL_GPUGraphicsPipelineCreateInfo pipelineDescription =
                world::buildSurfaceDepthGraphicsPipelineDescription(vertexShader.get(), fragmentShader.get(),
                                                                    colorTargetDescription, true,
                                                                    SDL_GPU_COMPAREOP_ALWAYS, SDL_GPU_CULLMODE_NONE);
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

[[nodiscard]] inline HorizonPanoramaPipelineSet acquireHorizonPanoramaPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    HorizonPanoramaPipelineSet pipelines{};
    pipelines.sweepGeometryPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/horizon-panorama/SweepHorizonPanoramaGeometry.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = horizonPanoramaSweepThreadGroupSize,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.shadeSlicePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/horizon-panorama/ShadeHorizonPanoramaSlice.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 4U,
        .threadCountX = horizonPanoramaShadeThreadGroupWidth,
        .threadCountY = horizonPanoramaShadeThreadGroupHeight,
        .threadCountZ = 1U,
        .samplerCount = 5U,
    });
    pipelines.compositeFallbackColorFormat = graphicsDevice.swapchainFormat();
    pipelines.compositeHdrPipeline = acquireHorizonPanoramaCompositePipeline(
        graphicsDevice, "horizon-panorama-composite", filmicPostProcess::hdrSceneTextureFormat);
    pipelines.compositeSdrPipeline = acquireHorizonPanoramaCompositePipeline(
        graphicsDevice, "horizon-panorama-composite", pipelines.compositeFallbackColorFormat);
    return pipelines;
}

} // namespace derivean::render::horizonPanorama
