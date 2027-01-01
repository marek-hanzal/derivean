#pragma once

#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/AcquireSurfaceDepthGraphicsPipeline.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::prismaticMeshlets {

struct PrismaticColumnMeshletPipelineSet {
    SDL_GPUComputePipeline* buildColumnsPipeline = nullptr;
    SDL_GPUGraphicsPipeline* visibilityPipeline = nullptr;
    SDL_GPUGraphicsPipeline* shadowDepthPipeline = nullptr;

    [[nodiscard]] bool isComplete() const noexcept {
        return buildColumnsPipeline != nullptr && visibilityPipeline != nullptr && shadowDepthPipeline != nullptr;
    }
};

[[nodiscard]] inline PrismaticColumnMeshletPipelineSet acquirePrismaticColumnMeshletPipelineSet(
    const device::GraphicsDevice& graphicsDevice) {
    PrismaticColumnMeshletPipelineSet pipelines{};
    pipelines.buildColumnsPipeline = graphicsDevice.acquireCachedTerrainComputePipeline({
        .resourcePath = "shader/prismatic-meshlets/BuildPrismaticColumnMeshlets.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 3U,
        .uniformBufferCount = 2U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
    });

    const device::ShaderLoadSpecification visibilityVertexSpecification{
        .resourcePath = "shader/prismatic-meshlets/PrismaticColumnMeshletVisibility.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    };
    const device::ShaderLoadSpecification visibilityFragmentSpecification{
        .resourcePath = "shader/prismatic-meshlets/PrismaticColumnMeshletVisibility.frag",
        .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
    };
    pipelines.visibilityPipeline = world::acquireSurfaceDepthGraphicsPipeline(
        graphicsDevice, "prismatic-column-meshlet-visibility", visibilityBuffer::visibilityPayloadTextureFormat,
        visibilityVertexSpecification, visibilityFragmentSpecification, true, SDL_GPU_COMPAREOP_GREATER,
        SDL_GPU_CULLMODE_BACK);

    const device::ShaderLoadSpecification shadowVertexSpecification{
        .resourcePath = "shader/prismatic-meshlets/PrismaticColumnMeshletDepthOnly.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    };
    pipelines.shadowDepthPipeline =
        world::acquireDepthOnlySurfacePipeline(graphicsDevice, "prismatic-column-meshlet", shadowVertexSpecification,
                                               world::SurfaceDepthPassMode::ShadowCascade, SDL_GPU_CULLMODE_BACK);
    return pipelines;
}

} // namespace derivean::render::prismaticMeshlets
