#pragma once

#include "device/fn/CreateEmbeddedShaders.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <format>
#include <string>
#include <vector>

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
    SDL_GPUDevice* gpuDevice, const std::vector<std::uint8_t>& bytecode,
    CatalogMacroComputePipelineSpecification specification, const char* stageLabel, std::string& errorMessageOut) {
    SDL_GPUComputePipelineCreateInfo createDescription{};
    createDescription.code = bytecode.data();
    createDescription.code_size = bytecode.size();
    createDescription.entrypoint = "computeMain";
    createDescription.format = render::device::embeddedGpuShaderFormat;
    createDescription.num_samplers = specification.samplerCount;
    createDescription.num_readonly_storage_buffers = specification.readOnlyStorageBufferCount;
    createDescription.num_readwrite_storage_textures = specification.readWriteStorageTextureCount;
    createDescription.num_readwrite_storage_buffers = specification.readWriteStorageBufferCount;
    createDescription.num_uniform_buffers = specification.uniformBufferCount;
    createDescription.threadcount_x = specification.threadCountX;
    createDescription.threadcount_y = specification.threadCountY;
    createDescription.threadcount_z = specification.threadCountZ;
    SDL_GPUComputePipeline* pipeline = SDL_CreateGPUComputePipeline(gpuDevice, &createDescription);
    if (pipeline == nullptr) {
        errorMessageOut = std::format("Macro {} compute pipeline creation failed: {}", stageLabel, SDL_GetError());
    }
    return pipeline;
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createMacroLandscapeGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat colorTargetFormat, const std::vector<std::uint8_t>& vertexBytecode,
    const std::vector<std::uint8_t>& fragmentBytecode, bool enableDepthAndBackfaceCull,
    std::uint32_t vertexSamplerCount, std::uint32_t vertexStorageBufferCount, std::uint32_t vertexUniformCount,
    std::uint32_t fragmentSamplerCount, std::uint32_t fragmentUniformCount, const char* stageLabel,
    std::string& errorMessageOut) {
    SDL_GPUShaderCreateInfo vertexDescription{};
    vertexDescription.code = vertexBytecode.data();
    vertexDescription.code_size = vertexBytecode.size();
    vertexDescription.stage = SDL_GPU_SHADERSTAGE_VERTEX;
    vertexDescription.entrypoint = "vertexMain";
    vertexDescription.format = render::device::embeddedGpuShaderFormat;
    vertexDescription.num_samplers = vertexSamplerCount;
    vertexDescription.num_storage_buffers = vertexStorageBufferCount;
    vertexDescription.num_uniform_buffers = vertexUniformCount;

    SDL_GPUShaderCreateInfo fragmentDescription{};
    fragmentDescription.code = fragmentBytecode.data();
    fragmentDescription.code_size = fragmentBytecode.size();
    fragmentDescription.stage = SDL_GPU_SHADERSTAGE_FRAGMENT;
    fragmentDescription.entrypoint = "fragmentMain";
    fragmentDescription.format = render::device::embeddedGpuShaderFormat;
    fragmentDescription.num_samplers = fragmentSamplerCount;
    fragmentDescription.num_uniform_buffers = fragmentUniformCount;

    SDL_GPUShader* vertexShader = SDL_CreateGPUShader(gpuDevice, &vertexDescription);
    SDL_GPUShader* fragmentShader = SDL_CreateGPUShader(gpuDevice, &fragmentDescription);
    if (vertexShader == nullptr || fragmentShader == nullptr) {
        errorMessageOut = std::format("Macro {} shader creation failed: {}", stageLabel, SDL_GetError());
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
    SDL_GPUGraphicsPipelineCreateInfo pipelineDescription{};
    pipelineDescription.vertex_shader = vertexShader;
    pipelineDescription.fragment_shader = fragmentShader;
    pipelineDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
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

    SDL_GPUGraphicsPipeline* pipeline = SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineDescription);
    SDL_ReleaseGPUShader(gpuDevice, vertexShader);
    SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
    if (pipeline == nullptr) {
        errorMessageOut = std::format("Macro {} graphics pipeline creation failed: {}", stageLabel, SDL_GetError());
    }
    return pipeline;
}

} // namespace derivean::catalog
