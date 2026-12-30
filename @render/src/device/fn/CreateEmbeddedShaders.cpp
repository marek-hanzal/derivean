#include "device/fn/CreateEmbeddedShaders.hpp"

#include "resource/fn/EmbeddedResources.hpp"

#include <cstdio>

namespace derivean::render::device {

SDL_GPUShader* createEmbeddedGraphicsShader(SDL_GPUDevice* gpuDevice,
                                            const ShaderLoadSpecification& specification) noexcept {
    if (gpuDevice == nullptr) {
        return nullptr;
    }
    const EmbeddedResourceView resourceView = findEmbeddedRenderResource(specification.resourcePath);
    if (resourceView.isEmpty()) {
        std::fprintf(stderr, "[render] Missing embedded shader: %.*s\n",
                     static_cast<int>(specification.resourcePath.size()), specification.resourcePath.data());
        return nullptr;
    }

    SDL_GPUShaderCreateInfo shaderInformation{};
    shaderInformation.code = resourceView.dataPointer;
    shaderInformation.code_size = resourceView.byteCount;
    shaderInformation.stage = specification.shaderStage;
    shaderInformation.num_samplers = specification.samplerCount;
    shaderInformation.num_storage_textures = specification.storageTextureCount;
    shaderInformation.num_storage_buffers = specification.storageBufferCount;
    shaderInformation.num_uniform_buffers = specification.uniformBufferCount;
    shaderInformation.entrypoint =
        (specification.shaderStage == SDL_GPU_SHADERSTAGE_VERTEX) ? "vertexMain" : "fragmentMain";
    shaderInformation.format = embeddedGpuShaderFormat;

    SDL_GPUShader* shaderHandle = SDL_CreateGPUShader(gpuDevice, &shaderInformation);
    if (shaderHandle == nullptr) {
        std::fprintf(stderr, "[render] SDL_CreateGPUShader failed (%.*s): %s\n",
                     static_cast<int>(specification.resourcePath.size()), specification.resourcePath.data(),
                     SDL_GetError());
    }
    return shaderHandle;
}

SDL_GPUComputePipeline* createEmbeddedGpuComputePipeline(SDL_GPUDevice* gpuDevice,
                                                         const ComputePipelineSpecification& specification) noexcept {
    if (gpuDevice == nullptr) {
        return nullptr;
    }
    const EmbeddedResourceView resourceView = findEmbeddedRenderResource(specification.resourcePath);
    if (resourceView.isEmpty()) {
        std::fprintf(stderr, "[render] Missing embedded compute shader: %.*s\n",
                     static_cast<int>(specification.resourcePath.size()), specification.resourcePath.data());
        return nullptr;
    }

    SDL_GPUComputePipelineCreateInfo pipelineInformation{};
    pipelineInformation.code = resourceView.dataPointer;
    pipelineInformation.code_size = resourceView.byteCount;
    pipelineInformation.entrypoint = "computeMain";
    pipelineInformation.format = embeddedGpuShaderFormat;
    pipelineInformation.num_readonly_storage_buffers = specification.readOnlyStorageBufferCount;
    pipelineInformation.num_readwrite_storage_buffers = specification.readWriteStorageBufferCount;
    pipelineInformation.num_readonly_storage_textures = specification.readOnlyStorageTextureCount;
    pipelineInformation.num_readwrite_storage_textures = specification.readWriteStorageTextureCount;
    pipelineInformation.num_uniform_buffers = specification.uniformBufferCount;
    pipelineInformation.num_samplers = specification.samplerCount;
    pipelineInformation.threadcount_x = specification.threadCountX;
    pipelineInformation.threadcount_y = specification.threadCountY;
    pipelineInformation.threadcount_z = specification.threadCountZ;

    SDL_GPUComputePipeline* pipelineHandle = SDL_CreateGPUComputePipeline(gpuDevice, &pipelineInformation);
    if (pipelineHandle == nullptr) {
        std::fprintf(stderr, "[render] SDL_CreateGPUComputePipeline failed (%.*s): %s\n",
                     static_cast<int>(specification.resourcePath.size()), specification.resourcePath.data(),
                     SDL_GetError());
    }
    return pipelineHandle;
}

} // namespace derivean::render::device
