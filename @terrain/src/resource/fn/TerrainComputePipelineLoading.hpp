#pragma once

#include "resource/fn/EmbeddedTerrainResources.hpp"
#include "resource/schema/EmbeddedComputePipelineSpecification.hpp"
#include "resource/schema/EmbeddedResourceView.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdio>

namespace derivean::terrain {

#if defined(__APPLE__)
inline constexpr SDL_GPUShaderFormat embeddedTerrainGpuShaderFormat = SDL_GPU_SHADERFORMAT_METALLIB;
#else
inline constexpr SDL_GPUShaderFormat embeddedTerrainGpuShaderFormat = SDL_GPU_SHADERFORMAT_DXIL;
#endif

[[nodiscard]] inline SDL_GPUComputePipeline* createComputePipelineFromEmbeddedView(
    SDL_GPUDevice* gpuDevice, EmbeddedResourceView resourceView,
    const EmbeddedComputePipelineSpecification& specification, const char* moduleLabel) noexcept {
    if (gpuDevice == nullptr) {
        return nullptr;
    }
    if (resourceView.isEmpty()) {
        const std::string_view debugPath = specification.resourcePath.debugTextView();
        if (!debugPath.empty()) {
            std::fprintf(stderr, "[%s] Missing embedded compute shader: %.*s\n", moduleLabel,
                         static_cast<int>(debugPath.size()), debugPath.data());
        } else {
            std::fprintf(stderr, "[%s] Missing embedded compute shader: 0x%016llX\n", moduleLabel,
                         static_cast<unsigned long long>(specification.resourcePath.identifier.value));
        }
        return nullptr;
    }

    SDL_GPUComputePipelineCreateInfo pipelineInformation{};
    pipelineInformation.code = resourceView.dataPointer;
    pipelineInformation.code_size = resourceView.byteCount;
    pipelineInformation.entrypoint = "computeMain";
    pipelineInformation.format = embeddedTerrainGpuShaderFormat;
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
        const std::string_view debugPath = specification.resourcePath.debugTextView();
        if (!debugPath.empty()) {
            std::fprintf(stderr, "[%s] SDL_CreateGPUComputePipeline failed (%.*s): %s\n", moduleLabel,
                         static_cast<int>(debugPath.size()), debugPath.data(), SDL_GetError());
        } else {
            std::fprintf(stderr, "[%s] SDL_CreateGPUComputePipeline failed (0x%016llX): %s\n", moduleLabel,
                         static_cast<unsigned long long>(specification.resourcePath.identifier.value), SDL_GetError());
        }
    }
    return pipelineHandle;
}

[[nodiscard]] inline SDL_GPUComputePipeline* createEmbeddedTerrainComputePipeline(
    SDL_GPUDevice* gpuDevice, const EmbeddedComputePipelineSpecification& specification) noexcept {
    static_cast<void>(engine::stringIdentifier::registerDebugStringIdentifier(specification.resourcePath));
    return createComputePipelineFromEmbeddedView(
        gpuDevice, findEmbeddedTerrainResourceByIdentifier(specification.resourcePath.identifier), specification,
        "terrain");
}

} // namespace derivean::terrain
