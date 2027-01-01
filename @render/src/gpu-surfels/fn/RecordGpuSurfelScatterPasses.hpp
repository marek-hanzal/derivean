#pragma once

#include "gpu-surfels/fn/AcquireGpuSurfelPipelines.hpp"
#include "gpu-surfels/fn/GpuSurfelBufferResources.hpp"
#include "gpu-surfels/schema/GpuSurfelBrickMetadata.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/SparseSdfGpuTransfer.hpp"
#include "sparse-sdf/schema/SparseSdfBrickBakeJob.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::gpuSurfels {

[[nodiscard]] inline bool uploadActiveSurfelBrickMetadata(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, const GpuSurfelBufferResources& resources,
    std::span<const GpuSurfelBrickMetadata> activeBricks) noexcept {
    if (activeBricks.empty()) {
        return true;
    }
    const auto clampedCount = static_cast<std::uint32_t>(
        std::min<std::size_t>(activeBricks.size(), terrain::sparseSdf::sparseSdfTotalBrickSlotCapacity));
    const std::uint32_t byteCount = clampedCount * static_cast<std::uint32_t>(sizeof(GpuSurfelBrickMetadata));
    return terrain::sparseSdf::detail::uploadContiguousBufferViaTransfer(
        device, commandBuffer, resources.brickMetadataTransferBuffer, resources.brickMetadataBuffer, 0U,
        activeBricks.data(), byteCount, true);
}

[[nodiscard]] inline bool recordSparseSdfSurfelScatterDispatches(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* scatterSurfelsPipeline,
    const GpuSurfelBufferResources& resources, SDL_GPUSampler* linearClampSampler, SDL_GPUTexture* brickAtlasTexture,
    SDL_GPUTexture* indirectionClipmapTexture, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUBuffer* stackRecipesBuffer, SDL_GPUBuffer* stratigraphyRecordsBuffer,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms,
    std::span<const terrain::sparseSdf::SparseSdfBrickBakeJob> scatterJobs) noexcept {
    if (scatterJobs.empty()) {
        return true;
    }
    if (scatterSurfelsPipeline == nullptr || brickAtlasTexture == nullptr || indirectionClipmapTexture == nullptr ||
        columnContextClipmapBuffer == nullptr || stackRecipesBuffer == nullptr ||
        stratigraphyRecordsBuffer == nullptr) {
        return false;
    }

    std::size_t jobOffset = 0U;
    while (jobOffset < scatterJobs.size()) {
        const auto batchCount = static_cast<std::uint32_t>(std::min<std::size_t>(
            scatterJobs.size() - jobOffset, terrain::sparseSdf::sparseSdfMaximumBakeJobsPerDispatch));
        const std::uint32_t byteCount =
            batchCount * static_cast<std::uint32_t>(sizeof(terrain::sparseSdf::SparseSdfBrickBakeJob));
        if (!terrain::sparseSdf::detail::uploadContiguousBufferViaTransfer(
                device, commandBuffer, resources.scatterJobsTransferBuffer, resources.scatterJobsBuffer, 0U,
                scatterJobs.data() + jobOffset, byteCount, true)) {
            return false;
        }

        // CRITICAL SDL_GPU CONTRACT: ALWAYS bind persistent surfelPoolBuffer, brickScatterSummaryBuffer, and
        // brickSlotOriginBuffer cycle=false!
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> readWriteBindings{{
            {.buffer = resources.surfelPoolBuffer, .cycle = false},
            {.buffer = resources.brickScatterSummaryBuffer, .cycle = false},
            {.buffer = resources.brickSlotOriginBuffer, .cycle = false},
        }};
        SDL_GPUComputePass* computePass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, readWriteBindings.data(), 3U);
        if (computePass == nullptr) {
            return false;
        }
        const SDL_GPUTextureSamplerBinding atlasSamplerBinding{brickAtlasTexture, linearClampSampler};
        const std::array<SDL_GPUBuffer*, 4U> readOnlyBuffers{resources.scatterJobsBuffer, columnContextClipmapBuffer,
                                                             stackRecipesBuffer, stratigraphyRecordsBuffer};
        const glm::uvec4 dispatchHeader{batchCount, 0U, 0U, 0U};

        SDL_BindGPUComputePipeline(computePass, scatterSurfelsPipeline);
        SDL_BindGPUComputeSamplers(computePass, 0U, &atlasSamplerBinding, 1U);
        SDL_BindGPUComputeStorageTextures(computePass, 0U, &indirectionClipmapTexture, 1U);
        SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(),
                                         static_cast<std::uint32_t>(readOnlyBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &dispatchHeader, sizeof(dispatchHeader));
        SDL_DispatchGPUCompute(computePass, batchCount, 1U, 1U);
        SDL_EndGPUComputePass(computePass);

        jobOffset += batchCount;
    }
    return true;
}

} // namespace derivean::render::gpuSurfels
