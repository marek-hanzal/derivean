#include "device/fn/CreateEmbeddedShaders.hpp"

#include "resource/fn/EmbeddedResources.hpp"
#include "resource/fn/TerrainComputePipelineLoading.hpp"

#include <cstdio>

namespace derivean::render::device {

SDL_GPUShader* createEmbeddedGraphicsShader(SDL_GPUDevice* gpuDevice,
                                            const ShaderLoadSpecification& specification) noexcept {
    if (gpuDevice == nullptr) {
        return nullptr;
    }
    const terrain::EmbeddedResourceView resourceView = findEmbeddedRenderResource(specification.resourcePath);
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

SDL_GPUComputePipeline* createEmbeddedGpuComputePipeline(
    SDL_GPUDevice* gpuDevice, const terrain::EmbeddedComputePipelineSpecification& specification) noexcept {
    return terrain::createComputePipelineFromEmbeddedView(
        gpuDevice, findEmbeddedRenderResource(specification.resourcePath), specification, "render");
}

} // namespace derivean::render::device
