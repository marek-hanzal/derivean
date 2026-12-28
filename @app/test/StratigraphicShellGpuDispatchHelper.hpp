#pragma once

#include "breakline-meshlets/schema/CompiledStratigraphicShellBlock.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "stratigraphic-shell/schema/StratigraphicShellRaymarchGpuQuery.hpp"
#include "stratigraphic-shell/schema/StratigraphicShellRaymarchResult.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstring>
#include <glm/vec4.hpp>
#include <span>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline bool dispatchStratigraphicShellRaymarchGpu(
    const render::device::GraphicsDevice& graphicsDevice,
    std::span<const engine::breaklineMeshlets::CompiledStratigraphicShellBlock> shellBlocks,
    std::span<const render::stratigraphicShell::StratigraphicShellRaymarchGpuQuery> raymarchQueries,
    std::vector<render::stratigraphicShell::StratigraphicShellRaymarchResult>& resultsOut) {
    using engine::breaklineMeshlets::CompiledStratigraphicShellBlock;
    using render::stratigraphicShell::StratigraphicShellRaymarchGpuQuery;
    using render::stratigraphicShell::StratigraphicShellRaymarchResult;

    resultsOut.clear();
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    if (gpuDevice == nullptr || shellBlocks.empty() || raymarchQueries.empty()) {
        return false;
    }

    SDL_GPUComputePipeline* computePipeline = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/stratigraphic-shell/StratigraphicShellEvaluate.comp",
        .readOnlyStorageBufferCount = 2U,
        .readWriteStorageBufferCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = 64U,
        .threadCountY = 1U,
        .threadCountZ = 1U,
    });
    if (computePipeline == nullptr) {
        return false;
    }

    const auto blockBytes = static_cast<std::uint32_t>(shellBlocks.size() * sizeof(CompiledStratigraphicShellBlock));
    const auto queryBytes =
        static_cast<std::uint32_t>(raymarchQueries.size() * sizeof(StratigraphicShellRaymarchGpuQuery));
    const auto resultBytes =
        static_cast<std::uint32_t>(raymarchQueries.size() * sizeof(StratigraphicShellRaymarchResult));

    const SDL_GPUBufferCreateInfo blockBufferSpecification{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, blockBytes, 0U};
    const SDL_GPUBufferCreateInfo queryBufferSpecification{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ, queryBytes, 0U};
    const SDL_GPUBufferCreateInfo resultBufferSpecification{SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, resultBytes, 0U};
    SDL_GPUBuffer* blockBuffer = SDL_CreateGPUBuffer(gpuDevice, &blockBufferSpecification);
    SDL_GPUBuffer* queryBuffer = SDL_CreateGPUBuffer(gpuDevice, &queryBufferSpecification);
    SDL_GPUBuffer* resultBuffer = SDL_CreateGPUBuffer(gpuDevice, &resultBufferSpecification);

    const SDL_GPUTransferBufferCreateInfo uploadSpecification{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
                                                              blockBytes + queryBytes, 0U};
    const SDL_GPUTransferBufferCreateInfo downloadSpecification{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD, resultBytes, 0U};
    SDL_GPUTransferBuffer* uploadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &uploadSpecification);
    SDL_GPUTransferBuffer* downloadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &downloadSpecification);

    bool succeeded = false;
    if (blockBuffer != nullptr && queryBuffer != nullptr && resultBuffer != nullptr && uploadBuffer != nullptr &&
        downloadBuffer != nullptr) {
        if (auto* mappedUpload = static_cast<std::uint8_t*>(SDL_MapGPUTransferBuffer(gpuDevice, uploadBuffer, false));
            mappedUpload != nullptr) {
            std::memcpy(mappedUpload, shellBlocks.data(), blockBytes);
            std::memcpy(mappedUpload + blockBytes, raymarchQueries.data(), queryBytes);
            SDL_UnmapGPUTransferBuffer(gpuDevice, uploadBuffer);

            if (SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(gpuDevice); commands != nullptr) {
                bool recordedAllPasses = false;
                if (SDL_GPUCopyPass* uploadPass = SDL_BeginGPUCopyPass(commands); uploadPass != nullptr) {
                    const SDL_GPUTransferBufferLocation blockSource{uploadBuffer, 0U};
                    const SDL_GPUBufferRegion blockDestination{blockBuffer, 0U, blockBytes};
                    SDL_UploadToGPUBuffer(uploadPass, &blockSource, &blockDestination, false);
                    const SDL_GPUTransferBufferLocation querySource{uploadBuffer, blockBytes};
                    const SDL_GPUBufferRegion queryDestination{queryBuffer, 0U, queryBytes};
                    SDL_UploadToGPUBuffer(uploadPass, &querySource, &queryDestination, false);
                    SDL_EndGPUCopyPass(uploadPass);

                    const SDL_GPUStorageBufferReadWriteBinding outputBinding{resultBuffer, true, 0U, 0U, 0U};
                    if (SDL_GPUComputePass* computePass =
                            SDL_BeginGPUComputePass(commands, nullptr, 0U, &outputBinding, 1U);
                        computePass != nullptr) {
                        const std::array<SDL_GPUBuffer*, 2U> readOnlyBuffers{blockBuffer, queryBuffer};
                        const glm::uvec4 dispatchUniforms{static_cast<std::uint32_t>(raymarchQueries.size()), 0U, 0U,
                                                          0U};
                        SDL_BindGPUComputePipeline(computePass, computePipeline);
                        SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(),
                                                         static_cast<Uint32>(readOnlyBuffers.size()));
                        SDL_PushGPUComputeUniformData(commands, 0U, &dispatchUniforms, sizeof(dispatchUniforms));
                        const auto groupCountX = static_cast<std::uint32_t>((raymarchQueries.size() + 63U) / 64U);
                        SDL_DispatchGPUCompute(computePass, groupCountX, 1U, 1U);
                        SDL_EndGPUComputePass(computePass);

                        if (SDL_GPUCopyPass* downloadPass = SDL_BeginGPUCopyPass(commands); downloadPass != nullptr) {
                            const SDL_GPUBufferRegion resultSource{resultBuffer, 0U, resultBytes};
                            const SDL_GPUTransferBufferLocation resultDestination{downloadBuffer, 0U};
                            SDL_DownloadFromGPUBuffer(downloadPass, &resultSource, &resultDestination);
                            SDL_EndGPUCopyPass(downloadPass);
                            recordedAllPasses = true;
                        }
                    }
                }

                if (recordedAllPasses) {
                    if (SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands); fence != nullptr) {
                        if (SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U)) {
                            if (const auto* mappedDownload = SDL_MapGPUTransferBuffer(gpuDevice, downloadBuffer, false);
                                mappedDownload != nullptr) {
                                resultsOut.resize(raymarchQueries.size());
                                std::memcpy(resultsOut.data(), mappedDownload, resultBytes);
                                SDL_UnmapGPUTransferBuffer(gpuDevice, downloadBuffer);
                                succeeded = true;
                            }
                        }
                        SDL_ReleaseGPUFence(gpuDevice, fence);
                    }
                } else {
                    SDL_CancelGPUCommandBuffer(commands);
                }
            }
        }
    }

    if (downloadBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
    }
    if (uploadBuffer != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, uploadBuffer);
    }
    if (resultBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, resultBuffer);
    }
    if (queryBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, queryBuffer);
    }
    if (blockBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, blockBuffer);
    }
    return succeeded;
}

} // namespace derivean::application::test
