#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <memory>

namespace derivean::render::gpuFluid {

struct GpuFluidPipelineSet {
    SDL_GPUComputePipeline* buildMeshletsPipeline = nullptr;
    SDL_GPUComputePipeline* resetIndirectPipeline = nullptr;
    SDL_GPUComputePipeline* cullMeshletsPipeline = nullptr;
    SDL_GPUGraphicsPipeline* opaqueVisibilityPipeline = nullptr;
    SDL_GPUGraphicsPipeline* opaqueShadowDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* translucentHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* translucentSdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* downsampleHdrPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return buildMeshletsPipeline != nullptr && resetIndirectPipeline != nullptr &&
               cullMeshletsPipeline != nullptr && opaqueVisibilityPipeline != nullptr &&
               opaqueShadowDepthPipeline != nullptr && translucentHdrPipeline != nullptr &&
               translucentSdrPipeline != nullptr && downsampleHdrPipeline != nullptr;
    }
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireTranslucentGpuFluidPipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    const SDL_GPUTextureFormat resolvedFormat =
        requestedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? requestedColorFormat : graphicsDevice.swapchainFormat();
    constexpr device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = "shader/gpu-fluid/GpuTranslucentFluid.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .samplerCount = 2U,
        .storageBufferCount = 2U,
        .uniformBufferCount = 2U,
    };
    constexpr device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = "shader/gpu-fluid/GpuTranslucentFluid.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 12U,
        .uniformBufferCount = 3U,
    };
    return world::acquireSurfaceDepthGraphicsPipeline(graphicsDevice, "gpu-fluid-translucent", resolvedFormat,
                                                      vertexSpecification, fragmentSpecification, true,
                                                      SDL_GPU_COMPAREOP_GREATER_OR_EQUAL, SDL_GPU_CULLMODE_BACK);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireOpaqueSceneDownsamplePipeline(
    const device::GraphicsDevice& graphicsDevice, SDL_GPUTextureFormat requestedColorFormat) {
    const SDL_GPUTextureFormat resolvedFormat =
        requestedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID ? requestedColorFormat : gpuFluidHdrColorFormat;
    return graphicsDevice.acquireCachedGraphicsPipeline(
        "gpu-fluid-opaque-scene-downsample", resolvedFormat, [&, resolvedFormat](SDL_GPUDevice* deviceHandle) {
            const auto releaseShader = [deviceHandle](SDL_GPUShader* shaderHandle) {
                SDL_ReleaseGPUShader(deviceHandle, shaderHandle);
            };
            constexpr device::ShaderLoadSpecification vertexSpecification{
                .resourcePath = "shader/hdr-bloom/HdrBloomFullscreen.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
            };
            constexpr device::ShaderLoadSpecification fragmentSpecification{
                .resourcePath = "shader/planet-surface/CopyOpaqueDepth.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 2U,
            };
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> vertexShader(
                graphicsDevice.createEmbeddedShader(vertexSpecification), releaseShader);
            const std::unique_ptr<SDL_GPUShader, decltype(releaseShader)> fragmentShader(
                graphicsDevice.createEmbeddedShader(fragmentSpecification), releaseShader);
            if (!vertexShader || !fragmentShader) {
                return static_cast<SDL_GPUGraphicsPipeline*>(nullptr);
            }
            const std::array<SDL_GPUColorTargetDescription, 2U> colorTargetDescriptions{{
                {.format = resolvedFormat},
                {.format = gpuFluidDepthCopyFormat},
            }};
            SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
            pipelineDescription.vertex_shader = vertexShader.get();
            pipelineDescription.fragment_shader = fragmentShader.get();
            pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineDescription.target_info.color_target_descriptions = colorTargetDescriptions.data();
            pipelineDescription.target_info.num_color_targets =
                static_cast<std::uint32_t>(colorTargetDescriptions.size());
            return SDL_CreateGPUGraphicsPipeline(deviceHandle, &pipelineDescription);
        });
}

[[nodiscard]] inline GpuFluidPipelineSet acquireGpuFluidPipelineSet(const device::GraphicsDevice& graphicsDevice) {
    GpuFluidPipelineSet pipelines{};
    pipelines.buildMeshletsPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-fluid/BuildGpuFluidMeshlets.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 2U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });
    pipelines.resetIndirectPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-meshlets/ResetGpuIndirectCommands.comp",
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.cullMeshletsPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-fluid/CullGpuFluidMeshlets.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });

    constexpr device::ShaderLoadSpecification opaqueVisibilityVertexSpecification{
        .resourcePath = "shader/gpu-fluid/GpuOpaqueFluidVisibility.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 2U,
        .uniformBufferCount = 2U,
    };
    constexpr device::ShaderLoadSpecification opaqueVisibilityFragmentSpecification{
        .resourcePath = "shader/gpu-fluid/GpuOpaqueFluidVisibility.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    pipelines.opaqueVisibilityPipeline = world::acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, "gpu-fluid-opaque-visibility", visibilityBuffer::visibilityPayloadTextureFormat,
        opaqueVisibilityVertexSpecification, opaqueVisibilityFragmentSpecification, true, SDL_GPU_COMPAREOP_GREATER,
        SDL_GPU_CULLMODE_BACK);

    constexpr device::ShaderLoadSpecification opaqueShadowVertexSpecification{
        .resourcePath = "shader/gpu-fluid/GpuOpaqueFluidDepthOnly.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 2U,
        .uniformBufferCount = 2U,
    };
    pipelines.opaqueShadowDepthPipeline = world::acquireDepthOnlySurfacePipeline(
        graphicsDevice, "gpu-fluid-opaque-shadow", opaqueShadowVertexSpecification,
        world::SurfaceDepthPassMode::ShadowCascade, SDL_GPU_CULLMODE_BACK,
        "shader/gpu-fluid/GpuOpaqueFluidDepthOnly.frag");

    pipelines.translucentHdrPipeline = acquireTranslucentGpuFluidPipeline(graphicsDevice, gpuFluidHdrColorFormat);
    pipelines.translucentSdrPipeline =
        acquireTranslucentGpuFluidPipeline(graphicsDevice, graphicsDevice.swapchainFormat());
    pipelines.downsampleHdrPipeline = acquireOpaqueSceneDownsamplePipeline(graphicsDevice, gpuFluidHdrColorFormat);
    return pipelines;
}

} // namespace derivean::render::gpuFluid
