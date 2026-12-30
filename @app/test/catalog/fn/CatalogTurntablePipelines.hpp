#pragma once

#include "device/fn/CreateEmbeddedShaders.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <format>
#include <string>
#include <vector>

namespace derivean::application::catalog {

struct CatalogComputePipelineLayout {
    std::uint32_t samplerCount = 0U;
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

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogShadeGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat colorTargetFormat, const std::vector<std::uint8_t>& vertexBytecode,
    const std::vector<std::uint8_t>& fragmentBytecode, std::string& errorMessageOut) {
    SDL_GPUShaderCreateInfo vertexCreateDescription{};
    vertexCreateDescription.code = vertexBytecode.data();
    vertexCreateDescription.code_size = vertexBytecode.size();
    vertexCreateDescription.stage = SDL_GPU_SHADERSTAGE_VERTEX;
    vertexCreateDescription.entrypoint = "vertexMain";
    vertexCreateDescription.format = render::device::embeddedGpuShaderFormat;

    SDL_GPUShaderCreateInfo fragmentCreateDescription{};
    fragmentCreateDescription.code = fragmentBytecode.data();
    fragmentCreateDescription.code_size = fragmentBytecode.size();
    fragmentCreateDescription.stage = SDL_GPU_SHADERSTAGE_FRAGMENT;
    fragmentCreateDescription.entrypoint = "fragmentMain";
    fragmentCreateDescription.format = render::device::embeddedGpuShaderFormat;
    fragmentCreateDescription.num_samplers = 2U;
    fragmentCreateDescription.num_storage_buffers = 1U;
    fragmentCreateDescription.num_uniform_buffers = 2U;

    SDL_GPUShader* vertexShader = SDL_CreateGPUShader(gpuDevice, &vertexCreateDescription);
    SDL_GPUShader* fragmentShader = SDL_CreateGPUShader(gpuDevice, &fragmentCreateDescription);
    if (vertexShader == nullptr || fragmentShader == nullptr) {
        errorMessageOut = std::format("Shade shader creation failed: {}", SDL_GetError());
        if (vertexShader != nullptr) {
            SDL_ReleaseGPUShader(gpuDevice, vertexShader);
        }
        if (fragmentShader != nullptr) {
            SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
        }
        return nullptr;
    }

    SDL_GPUColorTargetDescription colorTarget{};
    colorTarget.format = colorTargetFormat;
    SDL_GPUGraphicsPipelineCreateInfo pipelineCreateDescription{};
    pipelineCreateDescription.vertex_shader = vertexShader;
    pipelineCreateDescription.fragment_shader = fragmentShader;
    pipelineCreateDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineCreateDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipelineCreateDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipelineCreateDescription.target_info.color_target_descriptions = &colorTarget;
    pipelineCreateDescription.target_info.num_color_targets = 1U;
    pipelineCreateDescription.target_info.has_depth_stencil_target = false;

    SDL_GPUGraphicsPipeline* pipeline = SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineCreateDescription);
    SDL_ReleaseGPUShader(gpuDevice, vertexShader);
    SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
    if (pipeline == nullptr) {
        errorMessageOut = std::format("Shade graphics pipeline creation failed: {}", SDL_GetError());
    }
    return pipeline;
}

} // namespace derivean::application::catalog
