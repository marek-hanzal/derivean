#pragma once

#include "resource/fn/CatalogEmbeddedPipelines.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <string>
#include <string_view>

namespace derivean::catalog {

struct CatalogComputePipelineLayout {
    std::uint32_t samplerCount = 0U;
    std::uint32_t readOnlyStorageTextureCount = 0U;
    std::uint32_t readOnlyStorageBufferCount = 0U;
    std::uint32_t readWriteStorageTextureCount = 0U;
    std::uint32_t readWriteStorageBufferCount = 0U;
    std::uint32_t uniformBufferCount = 0U;
};

[[nodiscard]] inline SDL_GPUComputePipeline* createCatalogComputePipeline(SDL_GPUDevice* gpuDevice,
                                                                          std::string_view shaderKey,
                                                                          CatalogComputePipelineLayout layout,
                                                                          const char* stageLabel,
                                                                          std::string& errorMessageOut) {
    return createCatalogEmbeddedComputePipeline(gpuDevice, shaderKey,
                                                CatalogEmbeddedComputeSpecification{
                                                    .samplerCount = layout.samplerCount,
                                                    .readOnlyStorageTextureCount = layout.readOnlyStorageTextureCount,
                                                    .readOnlyStorageBufferCount = layout.readOnlyStorageBufferCount,
                                                    .readWriteStorageTextureCount = layout.readWriteStorageTextureCount,
                                                    .readWriteStorageBufferCount = layout.readWriteStorageBufferCount,
                                                    .uniformBufferCount = layout.uniformBufferCount,
                                                    .threadCountX = 8U,
                                                    .threadCountY = 8U,
                                                    .threadCountZ = 1U,
                                                },
                                                stageLabel, errorMessageOut);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogShadeGraphicsPipeline(SDL_GPUDevice* gpuDevice,
                                                                                 SDL_GPUTextureFormat colorTargetFormat,
                                                                                 std::string_view vertexShaderKey,
                                                                                 std::string_view fragmentShaderKey,
                                                                                 std::string& errorMessageOut) {
    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = colorTargetFormat;
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
    pipelineDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipelineDescription.target_info.color_target_descriptions = &colorTarget;
    pipelineDescription.target_info.num_color_targets = 1U;
    pipelineDescription.target_info.has_depth_stencil_target = false;
    return createCatalogEmbeddedGraphicsPipeline(gpuDevice, vertexShaderKey, fragmentShaderKey,
                                                 CatalogEmbeddedGraphicsShaderBindings{
                                                     .vertexSamplerCount = 0U,
                                                     .vertexStorageBufferCount = 0U,
                                                     .vertexUniformBufferCount = 0U,
                                                     .fragmentSamplerCount = 2U,
                                                     .fragmentStorageBufferCount = 1U,
                                                     .fragmentUniformBufferCount = 2U,
                                                 },
                                                 pipelineDescription, "Shade", errorMessageOut);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogPrismaticVisibilityGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, std::string_view vertexShaderKey, std::string_view fragmentShaderKey,
    std::string& errorMessageOut) {
    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = SDL_GPU_TEXTUREFORMAT_R32G32_UINT;
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
    pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    pipelineDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_BACK;
    pipelineDescription.rasterizer_state.enable_depth_clip = true;
    pipelineDescription.depth_stencil_state.enable_depth_test = true;
    pipelineDescription.depth_stencil_state.enable_depth_write = true;
    pipelineDescription.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER;
    pipelineDescription.target_info.color_target_descriptions = &colorTarget;
    pipelineDescription.target_info.num_color_targets = 1U;
    pipelineDescription.target_info.has_depth_stencil_target = true;
    pipelineDescription.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    return createCatalogEmbeddedGraphicsPipeline(gpuDevice, vertexShaderKey, fragmentShaderKey,
                                                 CatalogEmbeddedGraphicsShaderBindings{
                                                     .vertexSamplerCount = 0U,
                                                     .vertexStorageBufferCount = 1U,
                                                     .vertexUniformBufferCount = 2U,
                                                     .fragmentSamplerCount = 0U,
                                                     .fragmentStorageBufferCount = 0U,
                                                     .fragmentUniformBufferCount = 0U,
                                                 },
                                                 pipelineDescription, "Prismatic visibility", errorMessageOut);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogPrismaticShadowGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, std::string_view vertexShaderKey, std::string_view fragmentShaderKey,
    std::string& errorMessageOut) {
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
    pipelineDescription.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    pipelineDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_BACK;
    pipelineDescription.rasterizer_state.enable_depth_clip = false;
    pipelineDescription.depth_stencil_state.enable_depth_test = true;
    pipelineDescription.depth_stencil_state.enable_depth_write = true;
    pipelineDescription.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_LESS;
    pipelineDescription.target_info.color_target_descriptions = nullptr;
    pipelineDescription.target_info.num_color_targets = 0U;
    pipelineDescription.target_info.has_depth_stencil_target = true;
    pipelineDescription.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    return createCatalogEmbeddedGraphicsPipeline(gpuDevice, vertexShaderKey, fragmentShaderKey,
                                                 CatalogEmbeddedGraphicsShaderBindings{
                                                     .vertexSamplerCount = 0U,
                                                     .vertexStorageBufferCount = 1U,
                                                     .vertexUniformBufferCount = 1U,
                                                     .fragmentSamplerCount = 0U,
                                                     .fragmentStorageBufferCount = 0U,
                                                     .fragmentUniformBufferCount = 0U,
                                                 },
                                                 pipelineDescription, "Prismatic shadow", errorMessageOut);
}

} // namespace derivean::catalog
