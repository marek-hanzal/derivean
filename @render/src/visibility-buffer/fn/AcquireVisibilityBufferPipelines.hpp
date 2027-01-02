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
    SDL_GPUComputePipeline* resetDeferredTileClassificationPipeline = nullptr;
    SDL_GPUComputePipeline* classifyDeferredShadingTilesPipeline = nullptr;

    SDL_GPUGraphicsPipeline* deferredShadingClayHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingClaySdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFastFroxelHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFastFroxelSdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFullHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredShadingFullSdrPipeline = nullptr;

    SDL_GPUGraphicsPipeline* deferredTileFastVirtualTerrainHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredTileFastDrySingleHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredTileFastDryDualHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredTileFastWetSingleHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredTileFastDryTriplanarHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredTileGeneralFastFroxelHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* deferredTileClayHdrPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return dynamicVoxelVisibilityPipeline != nullptr && syncVisibilityDepthPipeline != nullptr &&
               buildHiZMultiMipPipeline != nullptr && resolveGpuTerrainMeshletPipeline != nullptr &&
               resolveProceduralArchetypeMeshletPipeline != nullptr && resolveOpaqueFluidPipeline != nullptr &&
               resolveDynamicVoxelPipeline != nullptr && resetDeferredTileClassificationPipeline != nullptr &&
               classifyDeferredShadingTilesPipeline != nullptr && deferredShadingClayHdrPipeline != nullptr &&
               deferredShadingClaySdrPipeline != nullptr && deferredShadingFastFroxelHdrPipeline != nullptr &&
               deferredShadingFastFroxelSdrPipeline != nullptr && deferredShadingFullHdrPipeline != nullptr &&
               deferredShadingFullSdrPipeline != nullptr && deferredTileFastVirtualTerrainHdrPipeline != nullptr &&
               deferredTileFastDrySingleHdrPipeline != nullptr && deferredTileFastDryDualHdrPipeline != nullptr &&
               deferredTileFastWetSingleHdrPipeline != nullptr && deferredTileFastDryTriplanarHdrPipeline != nullptr &&
               deferredTileGeneralFastFroxelHdrPipeline != nullptr && deferredTileClayHdrPipeline != nullptr;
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
    std::uint32_t fragmentUniformBufferCount, bool useClassifiedTileQuadVertexShader = false) {
    constexpr engine::stringIdentifier::CompileTimeStringIdentifier tileQuadVertexResourcePath{
        "shader/visibility-buffer/DeferredTileQuad.vert"};
    constexpr engine::stringIdentifier::CompileTimeStringIdentifier fullscreenVertexResourcePath{
        "shader/visibility-buffer/DeferredFullscreen.vert"};
    const device::ShaderLoadSpecification vertexSpecification{
        .resourcePath = useClassifiedTileQuadVertexShader ? tileQuadVertexResourcePath : fullscreenVertexResourcePath,
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = useClassifiedTileQuadVertexShader ? 1U : 0U,
        .uniformBufferCount = useClassifiedTileQuadVertexShader ? 2U : 1U,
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
    pipelines.resetDeferredTileClassificationPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ResetDeferredTileClassification.comp",
        .readWriteStorageBufferCount = 1U,
        .threadCountX = deferredTileResetThreadGroupSize,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    pipelines.classifyDeferredShadingTilesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/visibility-buffer/ClassifyDeferredShadingTiles.comp",
        .readOnlyStorageBufferCount = 4U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 3U,
        .threadCountX = deferredTileClassifyThreadGroupSize,
        .threadCountY = deferredTileClassifyThreadGroupSize,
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

    pipelines.deferredTileFastVirtualTerrainHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-tile-fast-virtual-terrain", hdrFormat,
                                              "shader/visibility-buffer/DeferredTileFastVirtualTerrain.frag", 4U, true);
    pipelines.deferredTileFastDrySingleHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-tile-fast-dry-single", hdrFormat,
                                              "shader/visibility-buffer/DeferredTileFastDrySingle.frag", 4U, true);
    pipelines.deferredTileFastDryDualHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-tile-fast-dry-dual", hdrFormat,
                                              "shader/visibility-buffer/DeferredTileFastDryDual.frag", 4U, true);
    pipelines.deferredTileFastWetSingleHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-tile-fast-wet-single", hdrFormat,
                                              "shader/visibility-buffer/DeferredTileFastWetSingle.frag", 4U, true);
    pipelines.deferredTileFastDryTriplanarHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-tile-fast-dry-triplanar", hdrFormat,
                                              "shader/visibility-buffer/DeferredTileFastDryTriplanar.frag", 4U, true);
    pipelines.deferredTileGeneralFastFroxelHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-tile-general-fast-froxel", hdrFormat,
                                              "shader/visibility-buffer/DeferredTileGeneralFastFroxel.frag", 4U, true);
    pipelines.deferredTileClayHdrPipeline =
        acquireDeferredSurfaceShadingPipeline(graphicsDevice, "visibility-buffer-tile-clay", hdrFormat,
                                              "shader/visibility-buffer/DeferredTileClay.frag", 4U, true);

    return pipelines;
}

} // namespace derivean::render::visibilityBuffer
