#include "device/fn/CreateEmbeddedShaders.hpp"

#include "resource/fn/EmbeddedResources.hpp"
#include "resource/fn/TerrainComputePipelineLoading.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"

#include <cstdio>

namespace derivean::render::device {

SDL_GPUShader* createEmbeddedGraphicsShader(SDL_GPUDevice* gpuDevice,
                                            const ShaderLoadSpecification& specification) noexcept {
    if (gpuDevice == nullptr) {
        return nullptr;
    }
    static_cast<void>(engine::stringIdentifier::registerDebugStringIdentifier(specification.resourcePath));
    const terrain::EmbeddedResourceView resourceView =
        findEmbeddedRenderResourceByIdentifier(specification.resourcePath.identifier);
    if (resourceView.isEmpty()) {
        const std::string_view debugPath = specification.resourcePath.debugTextView();
        if (!debugPath.empty()) {
            std::fprintf(stderr, "[render] Missing embedded shader: %.*s\n", static_cast<int>(debugPath.size()),
                         debugPath.data());
        } else {
            std::fprintf(stderr, "[render] Missing embedded shader: 0x%016llX\n",
                         static_cast<unsigned long long>(specification.resourcePath.identifier.value));
        }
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
        const std::string_view debugPath = specification.resourcePath.debugTextView();
        if (!debugPath.empty()) {
            std::fprintf(stderr, "[render] SDL_CreateGPUShader failed (%.*s): %s\n", static_cast<int>(debugPath.size()),
                         debugPath.data(), SDL_GetError());
        } else {
            std::fprintf(stderr, "[render] SDL_CreateGPUShader failed (0x%016llX): %s\n",
                         static_cast<unsigned long long>(specification.resourcePath.identifier.value), SDL_GetError());
        }
    }
    return shaderHandle;
}

SDL_GPUComputePipeline* createEmbeddedGpuComputePipeline(
    SDL_GPUDevice* gpuDevice, const terrain::EmbeddedComputePipelineSpecification& specification) noexcept {
    static_cast<void>(engine::stringIdentifier::registerDebugStringIdentifier(specification.resourcePath));
    return terrain::createComputePipelineFromEmbeddedView(
        gpuDevice, findEmbeddedRenderResourceByIdentifier(specification.resourcePath.identifier), specification,
        "render");
}

} // namespace derivean::render::device
