#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/constant/FilmicPostProcessSettings.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::visibilityBuffer {

struct VisibilityBufferPipelineSet {
    SDL_GPUGraphicsPipeline* dynamicVoxelVisibilityPipeline = nullptr;

    SDL_GPUComputePipeline* syncVisibilityDepthPipeline = nullptr;
    SDL_GPUComputePipeline* buildHiZMultiMipPipeline = nullptr;
    SDL_GPUComputePipeline* resolveGpuTerrainMeshletPipeline = nullptr;
    SDL_GPUComputePipeline* resolveProceduralArchetypeMeshletPipeline = nullptr;
    SDL_GPUComputePipeline* resolveOpaqueFluidPipeline = nullptr;
    SDL_GPUComputePipeline* resolveDynamicVoxelPipeline = nullptr;

    SDL_GPUGraphicsPipeline* deferredShadingClayHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingClaySdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFastFroxelHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFastFroxelSdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFullHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFullSdrPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return dynamicVoxelVisibilityPipeline != nullptr && syncVisibilityDepthPipeline != nullptr &&
               buildHiZMultiMipPipeline != nullptr && resolveGpuTerrainMeshletPipeline != nullptr &&
               resolveProceduralArchetypeMeshletPipeline != nullptr && resolveOpaqueFluidPipeline != nullptr &&
               resolveDynamicVoxelPipeline != nullptr && deferredShadingClayHdrPipeline != nullptr &&
               deferredShadingClaySdrPipeline != nullptr && deferredShadingFastFroxelHdrPipeline != nullptr &&
               deferredShadingFastFroxelSdrPipeline != nullptr && deferredShadingFullHdrPipeline != nullptr &&
               deferredShadingFullSdrPipeline != nullptr;
    }
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVisibilityRasterPipeline(
    const device::GraphicsDevice& graphicsDevice, engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier,
    engine::stringIdentifier::CompileTimeStringIdentifier vertexResourcePath, std::uint32_t vertexStorageBufferCount,
    std::uint32_t vertexUniformBufferCount, engine::stringIdentifier::CompileTimeStringIdentifier fragmentResourcePath,
    SDL_GPUCullMode cullMode) {
    const device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = vertexResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = vertexStorageBufferCount,
        .uniformBufferCount = vertexUniformBufferCount,
    };
    const device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = fragmentResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    return world::acquireSurfaceDepthGraphicsPipeline(graphicsDevice, cacheIdentifier, visibilityPayloadTextureFormat,
                                                      vertexSpecification, fragmentSpecification, true,
                                                      SDL_GPU_COMPAREOP_GREATER, cullMode);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireDeferredSurfaceShadingPipeline(
    const device::GraphicsDevice& graphicsDevice, engine::stringIdentifier::CompileTimeStringIdentifier cacheIdentifier,
    SDL_GPUTextureFormat colorTargetFormat, engine::stringIdentifier::CompileTimeStringIdentifier fragmentResourcePath,
    std::uint32_t fragmentUniformBufferCount) {
    const device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = "shader/visibility-buffer/DeferredFullscreen.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .uniformBufferCount = 1U,
    };
    const device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = fragmentResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 15U,
        .storageTextureCount = 1U,
        .storageBufferCount = 6U,
        .uniformBufferCount = fragmentUniformBufferCount,
    };
    return world::acquireSurfaceDepthGraphicsPipeline(graphicsDevice, cacheIdentifier, colorTargetFormat,
                                                      vertexSpecification, fragmentSpecification, true,
                                                      SDL_GPU_COMPAREOP_ALWAYS, SDL_GPU_CULLMODE_NONE);
}

[[nodiscard]] inline VisibilityBufferPipelineSet acquireVisibilityBufferPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    const SDL_GPUTextureFormat swapchainFormat = graphicsDevice.swapchainFormat();
    const SDL_GPUTextureFormat hdrFormat = filmicPostProcess::hdrSceneTextureFormat;

    VisibilityBufferPipelineSet pipelines{};
    pipelines.dynamicVoxelVisibilityPipeline = acquireVisibilityRasterPipeline(
        graphicsDevice, "visibility-buffer-dynamic-voxel",
        "shader/visibility-buffer/DynamicSurfaceVoxelVisibility.vert", 3U, 1U,
        "shader/visibility-buffer/VisibilityWriteInstanced.frag", SDL_GPU_CULLMODE_BACK);

    pipelines.syncVisibilityDepthPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/SyncVisibilityDepth.comp",
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    pipelines.buildHiZMultiMipPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/BuildHiZMultiMip.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 5U,
        .uniformBufferCount = 1U,
        .threadCountX = 16U,
        .threadCountY = 16U,
        .threadCountZ = 1U,
    });
    pipelines.resolveGpuTerrainMeshletPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResolveGpuMeshletVisibility.comp",
        .readOnlyStorageBufferCount = 7U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 4U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 4U,
    });
    pipelines.resolveProceduralArchetypeMeshletPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/prismatic-meshlets/ResolvePrismaticColumnVisibility.comp",
        .readOnlyStorageBufferCount = 5U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    pipelines.resolveOpaqueFluidPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResolveOpaqueFluidVisibility.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    pipelines.resolveDynamicVoxelPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResolveDynamicVoxelVisibility.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });

    pipelines.deferredShadingClayHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-clay", hdrFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingClay.frag", 4U);
    pipelines.deferredShadingClaySdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-clay", swapchainFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingClay.frag", 4U);
    pipelines.deferredShadingFastFroxelHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-fast-froxel", hdrFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingFastFroxel.frag", 4U);
    pipelines.deferredShadingFastFroxelSdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-fast-froxel", swapchainFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingFastFroxel.frag", 4U);
    pipelines.deferredShadingFullHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-full", hdrFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingFull.frag", 4U);
    pipelines.deferredShadingFullSdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-full", swapchainFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingFull.frag", 4U);

    return pipelines;
}

} // namespace derivean::render::visibilityBuffer
