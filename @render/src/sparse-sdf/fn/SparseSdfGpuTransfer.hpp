#pragma once

#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SparseSdfGpuSchemas.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <span>

namespace derivean::render::sparseSdf::detail {

[[nodiscard]] inline bool uploadContiguousBufferViaTransfer(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                            SDL_GPUTransferBuffer* transferBuffer,
                                                            SDL_GPUBuffer* destinationBuffer,
                                                            std::uint32_t destinationOffsetBytes,
                                                            const void* sourceData, std::uint32_t byteCount,
                                                            bool cycleTransfer) noexcept {
    if (byteCount == 0U || sourceData == nullptr || destinationBuffer == nullptr || transferBuffer == nullptr) {
        return true;
    }
    void* mapped = SDL_MapGPUTransferBuffer(device, transferBuffer, cycleTransfer);
    if (mapped == nullptr) {
        return false;
    }
    std::memcpy(mapped, sourceData, byteCount);
    SDL_UnmapGPUTransferBuffer(device, transferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{transferBuffer, 0U};
    const SDL_GPUBufferRegion destinationRegion{destinationBuffer, destinationOffsetBytes, byteCount};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, cycleTransfer);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

[[nodiscard]] inline bool uploadDirtyColumnContextSpans(SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer,
                                                        SDL_GPUTransferBuffer* clipmapTransferBuffer,
                                                        std::uint32_t transferCapacityBytes,
                                                        SDL_GPUBuffer* clipmapStorageBuffer,
                                                        std::span<const GpuColumnContextCell> cpuCells,
                                                        std::span<const DirtyClipmapBufferSpan> dirtySpans,
                                                        std::size_t& uploadedBytesOut) noexcept {
    if (dirtySpans.empty() || transferCapacityBytes < static_cast<std::uint32_t>(sizeof(GpuColumnContextCell))) {
        return true;
    }
    constexpr std::uint32_t cellByteStride = static_cast<std::uint32_t>(sizeof(GpuColumnContextCell));
    const std::uint32_t maximumCellsPerChunk = transferCapacityBytes / cellByteStride;

    std::size_t spanCursor = 0U;
    std::uint32_t cellOffsetInSpan = 0U;
    while (spanCursor < dirtySpans.size()) {
        auto* mappedBytes = static_cast<std::byte*>(SDL_MapGPUTransferBuffer(device, clipmapTransferBuffer, true));
        if (mappedBytes == nullptr) {
            return false;
        }
        const std::size_t chunkStartSpan = spanCursor;
        const std::uint32_t chunkStartCellOffset = cellOffsetInSpan;
        std::uint32_t chunkCellsUsed = 0U;

        while (spanCursor < dirtySpans.size() && chunkCellsUsed < maximumCellsPerChunk) {
            const DirtyClipmapBufferSpan& span = dirtySpans[spanCursor];
            const std::uint32_t remainingInSpan = span.cellCount - cellOffsetInSpan;
            const std::uint32_t copyCells = std::min(remainingInSpan, maximumCellsPerChunk - chunkCellsUsed);
            if (copyCells > 0U) {
                const std::uint32_t copyBytes = copyCells * cellByteStride;
                std::memcpy(mappedBytes + static_cast<std::size_t>(chunkCellsUsed) * cellByteStride,
                            cpuCells.data() + span.firstCellIndex + cellOffsetInSpan, copyBytes);
                chunkCellsUsed += copyCells;
                cellOffsetInSpan += copyCells;
            }
            if (cellOffsetInSpan >= span.cellCount) {
                ++spanCursor;
                cellOffsetInSpan = 0U;
            }
        }
        SDL_UnmapGPUTransferBuffer(device, clipmapTransferBuffer);

        if (chunkCellsUsed == 0U) {
            break;
        }
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (copyPass == nullptr) {
            return false;
        }
        std::size_t replaySpan = chunkStartSpan;
        std::uint32_t replayCellOffset = chunkStartCellOffset;
        std::uint32_t replayCellsDispatched = 0U;
        while (replayCellsDispatched < chunkCellsUsed && replaySpan < dirtySpans.size()) {
            const DirtyClipmapBufferSpan& span = dirtySpans[replaySpan];
            const std::uint32_t remainingInSpan = span.cellCount - replayCellOffset;
            const std::uint32_t copyCells = std::min(remainingInSpan, chunkCellsUsed - replayCellsDispatched);
            if (copyCells > 0U) {
                const std::uint32_t copyBytes = copyCells * cellByteStride;
                const SDL_GPUTransferBufferLocation sourceLocation{clipmapTransferBuffer,
                                                                   replayCellsDispatched * cellByteStride};
                const SDL_GPUBufferRegion destinationRegion{
                    clipmapStorageBuffer, (span.firstCellIndex + replayCellOffset) * cellByteStride, copyBytes};
                SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, false);
                replayCellsDispatched += copyCells;
                replayCellOffset += copyCells;
            }
            if (replayCellOffset >= span.cellCount) {
                ++replaySpan;
                replayCellOffset = 0U;
            }
        }
        SDL_EndGPUCopyPass(copyPass);
        uploadedBytesOut += static_cast<std::size_t>(chunkCellsUsed) * cellByteStride;
    }
    return true;
}

[[nodiscard]] inline bool recordIndirectionUpdateDispatches(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* updateIndirectionPipeline,
    SDL_GPUTexture* indirectionClipmapTexture, SDL_GPUBuffer* updatesStorageBuffer,
    SDL_GPUTransferBuffer* updatesTransferBuffer, std::span<const SparseSdfIndirectionUpdate> updates) noexcept {
    if (updates.empty()) {
        return true;
    }
    std::size_t offset = 0U;
    while (offset < updates.size()) {
        const auto batchCount = static_cast<std::uint32_t>(
            std::min<std::size_t>(updates.size() - offset, sparseSdfMaximumIndirectionUpdatesPerDispatch));
        const std::uint32_t byteCount = batchCount * static_cast<std::uint32_t>(sizeof(SparseSdfIndirectionUpdate));
        if (!uploadContiguousBufferViaTransfer(device, commandBuffer, updatesTransferBuffer, updatesStorageBuffer, 0U,
                                               updates.data() + offset, byteCount, true)) {
            return false;
        }
        // CRITICAL SDL_GPU CONTRACT: ALWAYS bind persistent indirectionClipmapTexture with cycle = false!
        const SDL_GPUStorageTextureReadWriteBinding indirectionWriteBinding{
            .texture = indirectionClipmapTexture,
            .mip_level = 0U,
            .layer = 0U,
            .cycle = false,
        };
        SDL_GPUComputePass* computePass =
            SDL_BeginGPUComputePass(commandBuffer, &indirectionWriteBinding, 1U, nullptr, 0U);
        if (computePass == nullptr) {
            return false;
        }
        const glm::uvec4 header{batchCount, 0U, 0U, 0U};
        SDL_BindGPUComputePipeline(computePass, updateIndirectionPipeline);
        SDL_BindGPUComputeStorageBuffers(computePass, 0U, &updatesStorageBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &header, sizeof(header));
        SDL_DispatchGPUCompute(computePass, (batchCount + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(computePass);
        offset += batchCount;
    }
    return true;
}

[[nodiscard]] inline bool recordBrickBakeDispatches(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, SDL_GPUComputePipeline* bakeBricksPipeline,
    SDL_GPUTexture* brickAtlasTexture, SDL_GPUBuffer* bakeJobsStorageBuffer,
    SDL_GPUTransferBuffer* bakeJobsTransferBuffer, SDL_GPUBuffer* columnContextClipmapBuffer,
    SDL_GPUBuffer* stackRecipesBuffer, SDL_GPUBuffer* stratigraphyRecordsBuffer,
    SDL_GPUBuffer* liveModificationDeltasBuffer, const SparseSdfGridUniforms& gridUniforms,
    std::span<const SparseSdfBrickBakeJob> bakeJobs) noexcept {
    if (bakeJobs.empty()) {
        return true;
    }
    std::size_t offset = 0U;
    while (offset < bakeJobs.size()) {
        const auto batchCount = static_cast<std::uint32_t>(
            std::min<std::size_t>(bakeJobs.size() - offset, sparseSdfMaximumBakeJobsPerDispatch));
        const std::uint32_t byteCount = batchCount * static_cast<std::uint32_t>(sizeof(SparseSdfBrickBakeJob));
        if (!uploadContiguousBufferViaTransfer(device, commandBuffer, bakeJobsTransferBuffer, bakeJobsStorageBuffer, 0U,
                                               bakeJobs.data() + offset, byteCount, true)) {
            return false;
        }
        // CRITICAL SDL_GPU CONTRACT: ALWAYS bind persistent R16_FLOAT brickAtlasTexture with cycle = false!
        const SDL_GPUStorageTextureReadWriteBinding atlasWriteBinding{
            .texture = brickAtlasTexture,
            .mip_level = 0U,
            .layer = 0U,
            .cycle = false,
        };
        SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, &atlasWriteBinding, 1U, nullptr, 0U);
        if (computePass == nullptr) {
            return false;
        }
        const std::array<SDL_GPUBuffer*, 5U> readOnlyBuffers{bakeJobsStorageBuffer, columnContextClipmapBuffer,
                                                             stackRecipesBuffer, stratigraphyRecordsBuffer,
                                                             liveModificationDeltasBuffer};
        const glm::uvec4 dispatchHeader{batchCount, 0U, 0U, 0U};
        SDL_BindGPUComputePipeline(computePass, bakeBricksPipeline);
        SDL_BindGPUComputeStorageBuffers(computePass, 0U, readOnlyBuffers.data(),
                                         static_cast<std::uint32_t>(readOnlyBuffers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &gridUniforms, sizeof(gridUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &dispatchHeader, sizeof(dispatchHeader));
        // 1 threadgroup of [9, 9, 1] per brick job, looping ly = 0..8 for 9x ColumnContextClipmap reuse.
        SDL_DispatchGPUCompute(computePass, batchCount, 1U, 1U);
        SDL_EndGPUComputePass(computePass);
        offset += batchCount;
    }
    return true;
}

} // namespace derivean::render::sparseSdf::detail
