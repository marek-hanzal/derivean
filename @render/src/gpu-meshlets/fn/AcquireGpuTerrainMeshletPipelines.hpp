#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::gpuMeshlets {

struct GpuTerrainMeshletPipelineSet {
    SDL_GPUComputePipeline* buildMeshletsPipeline = nullptr;
    SDL_GPUComputePipeline* resetIndirectPipeline = nullptr;
    SDL_GPUComputePipeline* cullMeshletsPipeline = nullptr;
    SDL_GPUGraphicsPipeline* visibilityPipeline = nullptr;
    SDL_GPUGraphicsPipeline* visibilityNoCutoutPipeline = nullptr;
    SDL_GPUGraphicsPipeline* shadowDepthPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return buildMeshletsPipeline != nullptr && resetIndirectPipeline != nullptr &&
               cullMeshletsPipeline != nullptr && visibilityPipeline != nullptr &&
               visibilityNoCutoutPipeline != nullptr && shadowDepthPipeline != nullptr;
    }
};

[[nodiscard]] inline GpuTerrainMeshletPipelineSet acquireGpuTerrainMeshletPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    GpuTerrainMeshletPipelineSet pipelines{};
    pipelines.buildMeshletsPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/gpu-meshlets/BuildGpuTerrainMeshlets.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageBufferCount = 2U,
        .uniformBufferCount = 3U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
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
        .resourcePath = "shader/gpu-meshlets/CullGpuTerrainMeshlets.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 4U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });

    constexpr device::ShaderLoadSpecification visibilityVertexSpecification{
        .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletVisibility.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 2U,
        .uniformBufferCount = 2U,
    };
    constexpr device::ShaderLoadSpecification visibilityFragmentSpecification{
        .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletVisibility.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    pipelines.visibilityPipeline = world::acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, "gpu-terrain-meshlet-visibility", visibilityBuffer::visibilityPayloadTextureFormat,
        visibilityVertexSpecification, visibilityFragmentSpecification, true, SDL_GPU_COMPAREOP_GREATER,
        SDL_GPU_CULLMODE_BACK);
    constexpr device::ShaderLoadSpecification visibilityNoCutoutFragmentSpecification{
        .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletVisibilityNoCutout.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    pipelines.visibilityNoCutoutPipeline = world::acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, "gpu-terrain-meshlet-visibility-no-cutout", visibilityBuffer::visibilityPayloadTextureFormat,
        visibilityVertexSpecification, visibilityNoCutoutFragmentSpecification, true, SDL_GPU_COMPAREOP_GREATER,
        SDL_GPU_CULLMODE_BACK);

    constexpr device::ShaderLoadSpecification shadowVertexSpecification{
        .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletDepthOnly.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 2U,
        .uniformBufferCount = 2U,
    };
    pipelines.shadowDepthPipeline =
        world::acquireDepthOnlySurfacePipeline(graphicsDevice, "gpu-terrain-meshlet-shadow", shadowVertexSpecification,
                                               world::SurfaceDepthPassMode::ShadowCascade, SDL_GPU_CULLMODE_BACK,
                                               "shader/planet-surface/SurfaceDepthOnly.frag");
    return pipelines;
}

} // namespace derivean::render::gpuMeshlets
