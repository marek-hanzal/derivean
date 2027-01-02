#pragma once

#include "resource/fn/CatalogEmbeddedPipelines.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string>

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
    SDL_GPUDevice* gpuDevice, engine::stringIdentifier::CompileTimeStringIdentifier shaderKey,
    CatalogMacroComputePipelineSpecification specification, const char* stageLabel, std::string& errorMessageOut) {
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
    SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat colorTargetFormat,
    engine::stringIdentifier::CompileTimeStringIdentifier vertexShaderKey,
    engine::stringIdentifier::CompileTimeStringIdentifier fragmentShaderKey, bool enableDepthTest,
    bool enableDepthWrite, bool enableBackfaceCull, bool enableAlphaBlend, SDL_GPUCompareOp depthCompareOperator,
    std::uint32_t vertexSamplerCount, std::uint32_t vertexStorageBufferCount, std::uint32_t vertexUniformCount,
    std::uint32_t fragmentSamplerCount, std::uint32_t fragmentUniformCount, const char* stageLabel,
    std::string& errorMessageOut) {
    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = colorTargetFormat;
    if (enableAlphaBlend) {
        colorTarget.blend_state.enable_blend = true;
        colorTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_SRC_ALPHA;
        colorTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
        colorTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
        colorTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
        colorTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
        colorTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;
    }
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
    pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    // Double-sided skirt indices seal convex cliff T-junctions while hardware backface culling accelerates terrain.
    pipelineDescription.rasterizer_state.cull_mode = enableBackfaceCull ? SDL_GPU_CULLMODE_BACK : SDL_GPU_CULLMODE_NONE;
    pipelineDescription.depth_stencil_state.enable_depth_test = enableDepthTest;
    pipelineDescription.depth_stencil_state.enable_depth_write = enableDepthWrite;
    pipelineDescription.depth_stencil_state.compare_op = depthCompareOperator;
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
