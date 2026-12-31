#pragma once

#include "device/fn/CreateEmbeddedShaders.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <format>
#include <string>
#include <vector>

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
                                                                          const std::vector<std::uint8_t>& bytecode,
                                                                          CatalogComputePipelineLayout layout,
                                                                          const char* stageLabel,
                                                                          std::string& errorMessageOut) {
    SDL_GPUComputePipelineCreateInfo pipelineCreateDescription{};
    pipelineCreateDescription.code = bytecode.data();
    pipelineCreateDescription.code_size = bytecode.size();
    pipelineCreateDescription.entrypoint = "computeMain";
    pipelineCreateDescription.format = render::device::embeddedGpuShaderFormat;
    pipelineCreateDescription.num_samplers = layout.samplerCount;
    pipelineCreateDescription.num_readonly_storage_textures = layout.readOnlyStorageTextureCount;
    pipelineCreateDescription.num_readonly_storage_buffers = layout.readOnlyStorageBufferCount;
    pipelineCreateDescription.num_readwrite_storage_textures = layout.readWriteStorageTextureCount;
    pipelineCreateDescription.num_readwrite_storage_buffers = layout.readWriteStorageBufferCount;
    pipelineCreateDescription.num_uniform_buffers = layout.uniformBufferCount;
    pipelineCreateDescription.threadcount_x = 8U;
    pipelineCreateDescription.threadcount_y = 8U;
    pipelineCreateDescription.threadcount_z = 1U;
    SDL_GPUComputePipeline* pipeline = SDL_CreateGPUComputePipeline(gpuDevice, &pipelineCreateDescription);
    if (pipeline == nullptr) {
        errorMessageOut = std::format("{} compute pipeline creation failed: {}", stageLabel, SDL_GetError());
    }
    return pipeline;
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogGraphicsPipelineFromBytecode(
    SDL_GPUDevice* gpuDevice, const std::vector<std::uint8_t>& vertexBytecode,
    const std::vector<std::uint8_t>& fragmentBytecode, std::uint32_t vertexStorageBufferCount,
    std::uint32_t vertexUniformBufferCount, std::uint32_t fragmentSamplerCount,
    std::uint32_t fragmentStorageBufferCount, std::uint32_t fragmentUniformBufferCount,
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription, const char* stageLabel, std::string& errorMessageOut) {
    SDL_GPUShaderCreateInfo vertexDescription{};
    vertexDescription.code = vertexBytecode.data();
    vertexDescription.code_size = vertexBytecode.size();
    vertexDescription.stage = SDL_GPU_SHADERSTAGE_VERTEX;
    vertexDescription.entrypoint = "vertexMain";
    vertexDescription.format = render::device::embeddedGpuShaderFormat;
    vertexDescription.num_storage_buffers = vertexStorageBufferCount;
    vertexDescription.num_uniform_buffers = vertexUniformBufferCount;

    SDL_GPUShaderCreateInfo fragmentDescription{};
    fragmentDescription.code = fragmentBytecode.data();
    fragmentDescription.code_size = fragmentBytecode.size();
    fragmentDescription.stage = SDL_GPU_SHADERSTAGE_FRAGMENT;
    fragmentDescription.entrypoint = "fragmentMain";
    fragmentDescription.format = render::device::embeddedGpuShaderFormat;
    fragmentDescription.num_samplers = fragmentSamplerCount;
    fragmentDescription.num_storage_buffers = fragmentStorageBufferCount;
    fragmentDescription.num_uniform_buffers = fragmentUniformBufferCount;

    SDL_GPUShader* vertexShader = SDL_CreateGPUShader(gpuDevice, &vertexDescription);
    SDL_GPUShader* fragmentShader = SDL_CreateGPUShader(gpuDevice, &fragmentDescription);
    if (vertexShader == nullptr || fragmentShader == nullptr) {
        errorMessageOut = std::format("{} shader creation failed: {}", stageLabel, SDL_GetError());
        if (vertexShader != nullptr) {
            SDL_ReleaseGPUShader(gpuDevice, vertexShader);
        }
        if (fragmentShader != nullptr) {
            SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
        }
        return nullptr;
    }

    pipelineDescription.vertex_shader = vertexShader;
    pipelineDescription.fragment_shader = fragmentShader;
    pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    SDL_GPUGraphicsPipeline* pipeline = SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineDescription);
    SDL_ReleaseGPUShader(gpuDevice, vertexShader);
    SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
    if (pipeline == nullptr) {
        errorMessageOut = std::format("{} graphics pipeline creation failed: {}", stageLabel, SDL_GetError());
    }
    return pipeline;
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogShadeGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat colorTargetFormat, const std::vector<std::uint8_t>& vertexBytecode,
    const std::vector<std::uint8_t>& fragmentBytecode, std::string& errorMessageOut) {
    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = colorTargetFormat;
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
    pipelineDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipelineDescription.target_info.color_target_descriptions = &colorTarget;
    pipelineDescription.target_info.num_color_targets = 1U;
    pipelineDescription.target_info.has_depth_stencil_target = false;
    return createCatalogGraphicsPipelineFromBytecode(gpuDevice, vertexBytecode, fragmentBytecode, 0U, 0U, 2U, 1U, 2U,
                                                     pipelineDescription, "Shade", errorMessageOut);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogPrismaticVisibilityGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, const std::vector<std::uint8_t>& vertexBytecode,
    const std::vector<std::uint8_t>& fragmentBytecode, std::string& errorMessageOut) {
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
    return createCatalogGraphicsPipelineFromBytecode(gpuDevice, vertexBytecode, fragmentBytecode, 1U, 2U, 0U, 0U, 0U,
                                                     pipelineDescription, "Prismatic visibility", errorMessageOut);
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogPrismaticShadowGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, const std::vector<std::uint8_t>& vertexBytecode,
    const std::vector<std::uint8_t>& fragmentBytecode, std::string& errorMessageOut) {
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
    return createCatalogGraphicsPipelineFromBytecode(gpuDevice, vertexBytecode, fragmentBytecode, 1U, 1U, 0U, 0U, 0U,
                                                     pipelineDescription, "Prismatic shadow", errorMessageOut);
}

} // namespace derivean::catalog
