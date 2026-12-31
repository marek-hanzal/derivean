#pragma once

#include "resource/fn/CatalogEmbeddedPipelines.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string>
#include <string_view>

namespace derivean::catalog {

struct CatalogMacroComputePipelineSpecification {
    std::uint32_t samplerCount = 0U;
    std::uint32_t readOnlyStorageBufferCount = 0U;
    std::uint32_t readWriteStorageTextureCount = 0U;
    std::uint32_t readWriteStorageBufferCount = 0U;
    std::uint32_t uniformBufferCount = 0U;
    std::uint32_t threadCountX = 8U;
    std::uint32_t threadCountY = 8U;
    std::uint32_t threadCountZ = 1U;
};

[[nodiscard]] inline SDL_GPUComputePipeline* createMacroLandscapeComputePipeline(
    SDL_GPUDevice* gpuDevice, std::string_view shaderKey, CatalogMacroComputePipelineSpecification specification,
    const char* stageLabel, std::string& errorMessageOut) {
    return createCatalogEmbeddedComputePipeline(
        gpuDevice, shaderKey,
        CatalogEmbeddedComputeSpecification{
            .samplerCount = specification.samplerCount,
            .readOnlyStorageTextureCount = 0U,
            .readOnlyStorageBufferCount = specification.readOnlyStorageBufferCount,
            .readWriteStorageTextureCount = specification.readWriteStorageTextureCount,
            .readWriteStorageBufferCount = specification.readWriteStorageBufferCount,
            .uniformBufferCount = specification.uniformBufferCount,
            .threadCountX = specification.threadCountX,
            .threadCountY = specification.threadCountY,
            .threadCountZ = specification.threadCountZ,
        },
        stageLabel, errorMessageOut);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createMacroLandscapeGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat colorTargetFormat, std::string_view vertexShaderKey,
    std::string_view fragmentShaderKey, bool enableDepthAndBackfaceCull, std::uint32_t vertexSamplerCount,
    std::uint32_t vertexStorageBufferCount, std::uint32_t vertexUniformCount, std::uint32_t fragmentSamplerCount,
    std::uint32_t fragmentUniformCount, const char* stageLabel, std::string& errorMessageOut) {
    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = colorTargetFormat;
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
    pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    // Double-sided skirt indices seal convex cliff T-junctions while hardware backface culling accelerates terrain.
    pipelineDescription.rasterizer_state.cull_mode =
        enableDepthAndBackfaceCull ? SDL_GPU_CULLMODE_BACK : SDL_GPU_CULLMODE_NONE;
    pipelineDescription.depth_stencil_state.enable_depth_test = enableDepthAndBackfaceCull;
    pipelineDescription.depth_stencil_state.enable_depth_write = enableDepthAndBackfaceCull;
    pipelineDescription.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER;
    pipelineDescription.target_info.color_target_descriptions = &colorTarget;
    pipelineDescription.target_info.num_color_targets = 1U;
    pipelineDescription.target_info.has_depth_stencil_target = true;
    pipelineDescription.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;

    return createCatalogEmbeddedGraphicsPipeline(gpuDevice, vertexShaderKey, fragmentShaderKey,
                                                 CatalogEmbeddedGraphicsShaderBindings{
                                                     .vertexSamplerCount = vertexSamplerCount,
                                                     .vertexStorageBufferCount = vertexStorageBufferCount,
                                                     .vertexUniformBufferCount = vertexUniformCount,
                                                     .fragmentSamplerCount = fragmentSamplerCount,
                                                     .fragmentStorageBufferCount = 0U,
                                                     .fragmentUniformBufferCount = fragmentUniformCount,
                                                 },
                                                 pipelineDescription, stageLabel, errorMessageOut);
}

} // namespace derivean::catalog
