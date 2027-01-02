#pragma once

#include "adaptive-terrain/schema/AdaptiveTerrainPipelineSet.hpp"
#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::adaptiveTerrain {

[[nodiscard]] inline AdaptiveTerrainPipelineSet acquireAdaptiveTerrainPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    AdaptiveTerrainPipelineSet pipelines{};
    pipelines.subdivideQuadtreePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/adaptive-terrain/SubdivideAdaptiveTerrainQuadtree.comp",
        .readOnlyStorageBufferCount = 3U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 3U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });
    pipelines.compactQuadtreeLevelPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/adaptive-terrain/CompactAdaptiveTerrainQuadtreeLevel.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 3U,
        .uniformBufferCount = 1U,
        .threadCountX = 256U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
        .samplerCount = 0U,
    });
    pipelines.buildPatchVerticesPipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/adaptive-terrain/BuildAdaptiveTerrainPatchVertices.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 2U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 1U,
    });

    constexpr device::ShaderLoadSpecification visibilityVertexSpecification{
        .resourcePath = "shader/adaptive-terrain/AdaptiveTerrainVisibility.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    };
    constexpr device::ShaderLoadSpecification visibilityFragmentSpecification{
        .resourcePath = "shader/gpu-meshlets/GpuTerrainMeshletVisibilityNoCutout.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    pipelines.visibilityPipeline = world::acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, "adaptive-terrain-visibility", visibilityBuffer::visibilityPayloadTextureFormat,
        visibilityVertexSpecification, visibilityFragmentSpecification, true, SDL_GPU_COMPAREOP_GREATER,
        SDL_GPU_CULLMODE_BACK);

    constexpr device::ShaderLoadSpecification shadowVertexSpecification{
        .resourcePath = "shader/adaptive-terrain/AdaptiveTerrainDepthOnly.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    };
    pipelines.shadowDepthPipeline =
        world::acquireDepthOnlySurfacePipeline(graphicsDevice, "adaptive-terrain-shadow", shadowVertexSpecification,
                                               world::SurfaceDepthPassMode::ShadowCascade, SDL_GPU_CULLMODE_BACK,
                                               "shader/planet-surface/SurfaceDepthOnly.frag");
    return pipelines;
}

} // namespace derivean::render::adaptiveTerrain
