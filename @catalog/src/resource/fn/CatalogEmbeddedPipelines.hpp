#pragma once

#include "device/fn/CreateEmbeddedShaders.hpp"
#include "resource/fn/CatalogResources.hpp"
#include "string-identifier/schema/CompileTimeStringIdentifier.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <format>
#include <string>

namespace derivean::catalog {

struct CatalogEmbeddedComputeSpecification {
    std::uint32_t samplerCount = 0U;
    std::uint32_t readOnlyStorageTextureCount = 0U;
    std::uint32_t readOnlyStorageBufferCount = 0U;
    std::uint32_t readWriteStorageTextureCount = 0U;
    std::uint32_t readWriteStorageBufferCount = 0U;
    std::uint32_t uniformBufferCount = 0U;
    std::uint32_t threadCountX = 8U;
    std::uint32_t threadCountY = 8U;
    std::uint32_t threadCountZ = 1U;
};

struct CatalogEmbeddedGraphicsShaderBindings {
    std::uint32_t vertexSamplerCount = 0U;
    std::uint32_t vertexStorageBufferCount = 0U;
    std::uint32_t vertexUniformBufferCount = 0U;
    std::uint32_t fragmentSamplerCount = 0U;
    std::uint32_t fragmentStorageBufferCount = 0U;
    std::uint32_t fragmentUniformBufferCount = 0U;
};

[[nodiscard]] inline SDL_GPUComputePipeline* createCatalogEmbeddedComputePipeline(
    SDL_GPUDevice* gpuDevice, engine::stringIdentifier::CompileTimeStringIdentifier shaderKey,
    CatalogEmbeddedComputeSpecification specification, const char* stageLabel, std::string& errorMessageOut) {
    const terrain::EmbeddedResourceView shaderView = requireEmbeddedCatalogResource(shaderKey, errorMessageOut);
    if (shaderView.isEmpty()) {
        return nullptr;
    }
    SDL_GPUComputePipelineCreateInfo createDescription{};
    createDescription.code = shaderView.dataPointer;
    createDescription.code_size = shaderView.byteCount;
    createDescription.entrypoint = "computeMain";
    createDescription.format = render::device::embeddedGpuShaderFormat;
    createDescription.num_samplers = specification.samplerCount;
    createDescription.num_readonly_storage_textures = specification.readOnlyStorageTextureCount;
    createDescription.num_readonly_storage_buffers = specification.readOnlyStorageBufferCount;
    createDescription.num_readwrite_storage_textures = specification.readWriteStorageTextureCount;
    createDescription.num_readwrite_storage_buffers = specification.readWriteStorageBufferCount;
    createDescription.num_uniform_buffers = specification.uniformBufferCount;
    createDescription.threadcount_x = specification.threadCountX;
    createDescription.threadcount_y = specification.threadCountY;
    createDescription.threadcount_z = specification.threadCountZ;
    SDL_GPUComputePipeline* pipeline = SDL_CreateGPUComputePipeline(gpuDevice, &createDescription);
    if (pipeline == nullptr) {
        errorMessageOut = std::format("{} compute pipeline creation failed: {}", stageLabel, SDL_GetError());
    }
    return pipeline;
}

[[nodiscard]] inline SDL_GPUGraphicsPipeline* createCatalogEmbeddedGraphicsPipeline(
    SDL_GPUDevice* gpuDevice, engine::stringIdentifier::CompileTimeStringIdentifier vertexShaderKey,
    engine::stringIdentifier::CompileTimeStringIdentifier fragmentShaderKey,
    CatalogEmbeddedGraphicsShaderBindings bindings, SDL_GPUGraphicsPipelineCreateInfo pipelineDescription,
    const char* stageLabel, std::string& errorMessageOut) {
    const terrain::EmbeddedResourceView vertexView = requireEmbeddedCatalogResource(vertexShaderKey, errorMessageOut);
    const terrain::EmbeddedResourceView fragmentView =
        vertexView.isEmpty() ? terrain::EmbeddedResourceView{}
                             : requireEmbeddedCatalogResource(fragmentShaderKey, errorMessageOut);
    if (vertexView.isEmpty() || fragmentView.isEmpty()) {
        return nullptr;
    }
    SDL_GPUShaderCreateInfo vertexDescription{};
    vertexDescription.code = vertexView.dataPointer;
    vertexDescription.code_size = vertexView.byteCount;
    vertexDescription.stage = SDL_GPU_SHADERSTAGE_VERTEX;
    vertexDescription.entrypoint = "vertexMain";
    vertexDescription.format = render::device::embeddedGpuShaderFormat;
    vertexDescription.num_samplers = bindings.vertexSamplerCount;
    vertexDescription.num_storage_buffers = bindings.vertexStorageBufferCount;
    vertexDescription.num_uniform_buffers = bindings.vertexUniformBufferCount;

    SDL_GPUShaderCreateInfo fragmentDescription{};
    fragmentDescription.code = fragmentView.dataPointer;
    fragmentDescription.code_size = fragmentView.byteCount;
    fragmentDescription.stage = SDL_GPU_SHADERSTAGE_FRAGMENT;
    fragmentDescription.entrypoint = "fragmentMain";
    fragmentDescription.format = render::device::embeddedGpuShaderFormat;
    fragmentDescription.num_samplers = bindings.fragmentSamplerCount;
    fragmentDescription.num_storage_buffers = bindings.fragmentStorageBufferCount;
    fragmentDescription.num_uniform_buffers = bindings.fragmentUniformBufferCount;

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

} // namespace derivean::catalog
