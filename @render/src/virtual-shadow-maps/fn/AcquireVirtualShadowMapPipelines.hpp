#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"
#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapPipelineSet.hpp"

#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::render::virtualShadowMaps {

namespace detail {

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVirtualShadowDepthGraphicsPipeline(
    const device::GraphicsDevice& graphicsDevice, engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier,
    const device::ShaderLoadSpecification& vertexSpecification,
    const device::ShaderLoadSpecification& fragmentSpecification, SDL_GPUCompareOp depthCompareOperation,
    SDL_GPUCullMode cullMode, bool enableDepthClip) {
    return graphicsDevice.acquireCachedGraphicsPipeline(
        cacheIdentifier, SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
        [&, depthCompareOperation, cullMode, enableDepthClip](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }
            SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
            pipelineDescription.vertex_shader = vertexShader.get();
            pipelineDescription.fragment_shader = fragmentShader.get();
            pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineDescription.rasterizer_state.cull_mode = cullMode;
            pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
            pipelineDescription.rasterizer_state.enable_depth_clip = enableDepthClip;
            pipelineDescription.target_info.color_target_descriptions = nullptr;
            pipelineDescription.target_info.num_color_targets = 0U;
            pipelineDescription.target_info.has_depth_stencil_target = true;
            pipelineDescription.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
            pipelineDescription.depth_stencil_state.enable_depth_test = true;
            pipelineDescription.depth_stencil_state.enable_depth_write = true;
            pipelineDescription.depth_stencil_state.compare_op = depthCompareOperation;
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

} // namespace detail

[[nodiscard]] inline VirtualShadowMapPipelineSet acquireVirtualShadowMapPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    VirtualShadowMapPipelineSet pipelines{};
    pipelines.preparePagesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-shadow-maps/PrepareVirtualShadowPages.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 4U,
        .uniformBufferCount = 1U,
        .threadCountX = virtualShadowPrepareThreadGroupSize,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.markPagesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-shadow-maps/MarkVirtualShadowPages.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = virtualShadowMarkThreadGroupSize,
        .threadCountY = virtualShadowMarkThreadGroupSize,
        .threadCountZ = 1U,
    });
    pipelines.allocatePagesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-shadow-maps/AllocateVirtualShadowPages.comp",
        .readOnlyStorageBufferCount = 0U,
        .readWriteStorageBufferCount = 5U,
        .uniformBufferCount = 1U,
        .threadCountX = virtualShadowAllocateThreadGroupSize,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.cullAdaptivePatchesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/virtual-shadow-maps/CullAdaptivePatchesForDirtyVirtualShadowPages.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 2U,
        .threadCountX = virtualShadowCullThreadGroupSize,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });

    constexpr device::ShaderLoadSpecification clearVertexSpecification{
        .resourcePath = "shader/virtual-shadow-maps/ClearVirtualShadowDirtyPages.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 0U,
    };
    constexpr device::ShaderLoadSpecification depthOnlyFragmentSpecification{
        .resourcePath = "shader/virtual-shadow-maps/VirtualShadowDepthOnly.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    pipelines.clearDirtyPagesPipeline = detail::acquireVirtualShadowDepthGraphicsPipeline(
        graphicsDevice, "virtual-shadow-maps-clear-dirty-pages", clearVertexSpecification,
        depthOnlyFragmentSpecification, SDL_GPU_COMPAREOP_ALWAYS, SDL_GPU_CULLMODE_NONE, true);

    constexpr device::ShaderLoadSpecification renderVertexSpecification{
        .resourcePath = "shader/virtual-shadow-maps/RenderVirtualShadowPage.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 3U,
        .uniformBufferCount = 2U,
    };
    constexpr device::ShaderLoadSpecification renderFragmentSpecification{
        .resourcePath = "shader/virtual-shadow-maps/RenderVirtualShadowPage.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    pipelines.renderDirtyPagesPipeline = detail::acquireVirtualShadowDepthGraphicsPipeline(
        graphicsDevice, "virtual-shadow-maps-render-dirty-pages", renderVertexSpecification,
        renderFragmentSpecification, SDL_GPU_COMPAREOP_LESS, SDL_GPU_CULLMODE_BACK, false);
    return pipelines;
}

} // namespace derivean::render::virtualShadowMaps
