#pragma once

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>
#include <string_view>

namespace derivean::render::visibilityBuffer {

struct VisibilityBufferPipelineSet {
    SDL_GPUGraphicsPipeline* cdlodVisibilityPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricVisibilityPipeline = nullptr;
    SDL_GPUGraphicsPipeline* archetypeInstanceSolidVisibilityPipeline = nullptr;
    SDL_GPUGraphicsPipeline* archetypeInstanceDoubleSidedVisibilityPipeline = nullptr;
    SDL_GPUGraphicsPipeline* opaqueFluidVisibilityPipeline = nullptr;
    SDL_GPUGraphicsPipeline* dynamicVoxelVisibilityPipeline = nullptr;

    SDL_GPUComputePipeline* syncVisibilityDepthPipeline = nullptr;
    SDL_GPUComputePipeline* resolveCdlodPipeline = nullptr;
    SDL_GPUComputePipeline* resolveVolumetricPipeline = nullptr;
    SDL_GPUComputePipeline* resolveArchetypeInstancePipeline = nullptr;
    SDL_GPUComputePipeline* resolveOpaqueFluidPipeline = nullptr;
    SDL_GPUComputePipeline* resolveDynamicVoxelPipeline = nullptr;

    SDL_GPUGraphicsPipeline* deferredShadingFastFroxelHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFastFroxelSdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFullHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFullSdrPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return cdlodVisibilityPipeline != nullptr && volumetricVisibilityPipeline != nullptr &&
               archetypeInstanceSolidVisibilityPipeline != nullptr &&
               archetypeInstanceDoubleSidedVisibilityPipeline != nullptr && opaqueFluidVisibilityPipeline != nullptr &&
               dynamicVoxelVisibilityPipeline != nullptr && syncVisibilityDepthPipeline != nullptr &&
               resolveCdlodPipeline != nullptr && resolveVolumetricPipeline != nullptr &&
               resolveArchetypeInstancePipeline != nullptr && resolveOpaqueFluidPipeline != nullptr &&
               resolveDynamicVoxelPipeline != nullptr && deferredShadingFastFroxelHdrPipeline != nullptr &&
               deferredShadingFastFroxelSdrPipeline != nullptr && deferredShadingFullHdrPipeline != nullptr &&
               deferredShadingFullSdrPipeline != nullptr;
    }
};

[[nodiscard]] inline SDL_GPUGraphicsPipeline* acquireVisibilityRasterPipeline(
    const device::GraphicsDevice& graphicsDevice, std::string_view cacheIdentifier, std::string_view vertexResourcePath,
    std::uint32_t vertexStorageBufferCount, std::string_view fragmentResourcePath, SDL_GPUCullMode cullMode) {
    const device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = vertexResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = vertexStorageBufferCount,
        .uniformBufferCount = 2U,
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
    const device::GraphicsDevice& graphicsDevice, std::string_view cacheIdentifier,
    SDL_GPUTextureFormat colorTargetFormat, std::string_view fragmentResourcePath,
    std::uint32_t fragmentUniformBufferCount) {
    const device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = "shader/visibility-buffer/DeferredFullscreen.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .uniformBufferCount = 1U,
    };
    const device::ShaderLoadSpecification fragmentSpecification{
        .resourcePath = fragmentResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
        .samplerCount = 10U,
        .storageBufferCount = 2U,
        .uniformBufferCount = fragmentUniformBufferCount,
    };
    return world::acquireSurfaceDepthGraphicsPipeline(graphicsDevice, cacheIdentifier, colorTargetFormat,
                                                      vertexSpecification, fragmentSpecification, true,
                                                      SDL_GPU_COMPAREOP_ALWAYS, SDL_GPU_CULLMODE_NONE);
}

[[nodiscard]] inline VisibilityBufferPipelineSet acquireVisibilityBufferPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    const SDL_GPUTextureFormat swapchainFormat = graphicsDevice.swapchainFormat();
    const SDL_GPUTextureFormat hdrFormat = world::hdrSceneTextureFormat;

    VisibilityBufferPipelineSet pipelines{};
    pipelines.cdlodVisibilityPipeline = acquireVisibilityRasterPipeline(
        graphicsDevice, "visibility-buffer-cdlod", "shader/visibility-buffer/CdlodVisibility.vert", 1U,
        "shader/visibility-buffer/VisibilityWrite.frag", SDL_GPU_CULLMODE_BACK);
    pipelines.volumetricVisibilityPipeline = acquireVisibilityRasterPipeline(
        graphicsDevice, "visibility-buffer-volumetric", "shader/visibility-buffer/VolumetricVisibility.vert", 1U,
        "shader/visibility-buffer/VisibilityWrite.frag", SDL_GPU_CULLMODE_BACK);
    pipelines.archetypeInstanceSolidVisibilityPipeline = acquireVisibilityRasterPipeline(
        graphicsDevice, "visibility-buffer-instance-solid", "shader/visibility-buffer/ArchetypeInstanceVisibility.vert",
        2U, "shader/visibility-buffer/VisibilityWriteInstanced.frag", SDL_GPU_CULLMODE_BACK);
    pipelines.archetypeInstanceDoubleSidedVisibilityPipeline = acquireVisibilityRasterPipeline(
        graphicsDevice, "visibility-buffer-instance-double-sided",
        "shader/visibility-buffer/ArchetypeInstanceVisibility.vert", 2U,
        "shader/visibility-buffer/VisibilityWriteInstanced.frag", SDL_GPU_CULLMODE_NONE);
    pipelines.opaqueFluidVisibilityPipeline = acquireVisibilityRasterPipeline(
        graphicsDevice, "visibility-buffer-opaque-fluid", "shader/visibility-buffer/OpaqueFluidVisibility.vert", 1U,
        "shader/visibility-buffer/OpaqueFluidVisibility.frag", SDL_GPU_CULLMODE_BACK);
    pipelines.dynamicVoxelVisibilityPipeline = acquireVisibilityRasterPipeline(
        graphicsDevice, "visibility-buffer-dynamic-voxel",
        "shader/visibility-buffer/DynamicSurfaceVoxelVisibility.vert", 2U,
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
    pipelines.resolveCdlodPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResolveCdlodVisibility.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    pipelines.resolveVolumetricPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResolveVolumetricVisibility.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    pipelines.resolveArchetypeInstancePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResolveArchetypeInstanceVisibility.comp",
        .readOnlyStorageBufferCount = 5U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    pipelines.resolveOpaqueFluidPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResolveOpaqueFluidVisibility.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });
    pipelines.resolveDynamicVoxelPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResolveDynamicVoxelVisibility.comp",
        .readOnlyStorageBufferCount = 5U,
        .readWriteStorageBufferCount = 1U,
        .readOnlyStorageTextureCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = visibilityComputeThreadGroupSize,
        .threadCountY = visibilityComputeThreadGroupSize,
        .threadCountZ = 1U,
    });

    pipelines.deferredShadingFastFroxelHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-fast-froxel", hdrFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingFastFroxel.frag", 3U);
    pipelines.deferredShadingFastFroxelSdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-fast-froxel", swapchainFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingFastFroxel.frag", 3U);
    pipelines.deferredShadingFullHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-full", hdrFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingFull.frag", 4U);
    pipelines.deferredShadingFullSdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-deferred-full", swapchainFormat,
                                              "shader/visibility-buffer/DeferredSurfaceShadingFull.frag", 4U);

    return pipelines;
}

} // namespace derivean::render::visibilityBuffer
