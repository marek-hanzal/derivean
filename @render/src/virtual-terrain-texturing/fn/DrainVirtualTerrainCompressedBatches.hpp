#pragma once

#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "virtual-terrain-texturing/fn/VirtualTerrainCompressedBatchHelpers.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingPipelineSet.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingResources.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <span>

namespace derivean::render::virtualTerrainTexturing::detail {

struct VirtualTerrainColdDrainSummary {
    std::uint32_t requestedPageCount = 0U;
    std::uint32_t cachedHitPageCount = 0U;
    std::uint32_t bakedDirtyPageCount = 0U;
    std::uint32_t allocatedPhysicalPages = 0U;
    std::uint32_t evictedPhysicalPages = 0U;
    std::uint32_t pendingBudgetDeferredPages = 0U;
    std::uint32_t frameIndex = 0U;
    std::uint64_t uploadedPageCount = 0U;
    bool succeeded = false;
};

struct VirtualTerrainDownloadedBatch {
    std::array<std::uint32_t, virtualTerrainCounterWordCount> counterWords{};
    std::array<VirtualTerrainPendingCompressedPageDescriptor, virtualTerrainCompressedBatchPageCapacity> descriptors{};
    std::uint32_t batchPageCount = 0U;
    bool valid = false;
};

[[nodiscard]] inline bool submitCommandBufferAndWait(SDL_GPUDevice* device,
                                                     SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (device == nullptr || commandBuffer == nullptr) {
        return false;
    }
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    if (fence == nullptr) {
        return false;
    }
    const bool waited = SDL_WaitForGPUFences(device, true, &fence, 1U);
    SDL_ReleaseGPUFence(device, fence);
    return waited;
}

[[nodiscard]] inline VirtualTerrainDownloadedBatch readDownloadedCompressedBatch(
    SDL_GPUDevice* device, SDL_GPUTransferBuffer* downloadTransferBuffer,
    std::uint8_t* destinationCompressedBytes) noexcept {
    VirtualTerrainDownloadedBatch result{};
    if (device == nullptr || downloadTransferBuffer == nullptr || destinationCompressedBytes == nullptr) {
        return result;
    }
    const auto* mappedBytes =
        static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device, downloadTransferBuffer, false));
    if (mappedBytes == nullptr) {
        return result;
    }
    std::memcpy(result.counterWords.data(), mappedBytes + virtualTerrainDownloadCountersByteOffset,
                sizeof(result.counterWords));
    const std::uint32_t batchCount = std::min(result.counterWords[2U], virtualTerrainCompressedBatchPageCapacity);
    const std::uint32_t frameIndex = result.counterWords[6U];
    if (batchCount > 0U) {
        for (std::uint32_t pageIndex = 0U; pageIndex < batchCount; ++pageIndex) {
            const std::uint32_t packedTileAndSlot =
                result.counterWords[virtualTerrainCompressedJobMetadataWordOffset + pageIndex];
            const std::uint32_t physicalPageIndex = packedTileAndSlot & 0xFFFFU;
            const std::uint32_t virtualSlotIndex = packedTileAndSlot >> 16U;
            result.descriptors[pageIndex] = VirtualTerrainPendingCompressedPageDescriptor{
                .physicalTileColumn = physicalPageIndex % virtualTerrainPhysicalAtlasColumns,
                .physicalTileRow = physicalPageIndex / virtualTerrainPhysicalAtlasColumns,
                .virtualSlotIndex = virtualSlotIndex,
                .jobFrameIndex = frameIndex,
            };
        }
        const std::size_t payloadBytes =
            static_cast<std::size_t>(batchCount) * 2ULL * static_cast<std::size_t>(virtualTerrainCompressedPageBytes);
        std::memcpy(destinationCompressedBytes, mappedBytes + virtualTerrainDownloadBlocksByteOffset, payloadBytes);
    }
    SDL_UnmapGPUTransferBuffer(device, downloadTransferBuffer);
    result.batchPageCount = batchCount;
    result.valid = true;
    return result;
}

[[nodiscard]] inline VirtualTerrainColdDrainSummary drainColdCompressedBatchesSynchronously(
    SDL_GPUDevice* device, const VirtualTerrainTexturingPipelineSet& pipelines,
    VirtualTerrainTexturingResources& resources, const VirtualTerrainTexturingUniforms& baseUniforms,
    const VirtualTerrainBakeAndCompressInputs& bakeInputs) noexcept {
    VirtualTerrainColdDrainSummary summary{};
    if (device == nullptr || !resources.isReady() || !resources.compressedAtlasEnabled ||
        resources.telemetrySlots[0U].downloadTransferBuffer == nullptr) {
        return summary;
    }

    SDL_GPUTransferBuffer* const transferBuffer = resources.telemetrySlots[0U].downloadTransferBuffer;
    {
        SDL_GPUCommandBuffer* initialDownload = SDL_AcquireGPUCommandBuffer(device);
        if (initialDownload == nullptr) {
            return summary;
        }
        if (!recordBatchDownloadCopyPass(initialDownload, resources, transferBuffer, true)) {
            SDL_CancelGPUCommandBuffer(initialDownload);
            return summary;
        }
        if (!submitCommandBufferAndWait(device, initialDownload)) {
            return summary;
        }
    }

    VirtualTerrainDownloadedBatch batch =
        readDownloadedCompressedBatch(device, transferBuffer, resources.compressedCpuUploadStagingBytes.get());
    if (!batch.valid) {
        return summary;
    }

    summary.requestedPageCount = batch.counterWords[0U];
    summary.cachedHitPageCount = batch.counterWords[1U];
    summary.bakedDirtyPageCount = batch.batchPageCount;
    summary.allocatedPhysicalPages = batch.counterWords[3U];
    summary.evictedPhysicalPages = batch.counterWords[4U];
    summary.pendingBudgetDeferredPages = batch.counterWords[5U];
    summary.frameIndex = batch.counterWords[6U];

    constexpr std::uint32_t maximumDrainIterations =
        (virtualTerrainMaximumDirtyPagesPerFrame / virtualTerrainCompressedBatchPageCapacity) + 2U;
    for (std::uint32_t iteration = 0U; iteration < maximumDrainIterations; ++iteration) {
        if (batch.batchPageCount == 0U && summary.pendingBudgetDeferredPages == 0U) {
            summary.succeeded = true;
            return summary;
        }
        const bool launchNextBatch = summary.pendingBudgetDeferredPages > 0U &&
                                     summary.bakedDirtyPageCount < virtualTerrainMaximumDirtyPagesPerFrame;

        SDL_GPUCommandBuffer* drainCommands = SDL_AcquireGPUCommandBuffer(device);
        if (drainCommands == nullptr) {
            return summary;
        }
        const std::span<const VirtualTerrainPendingCompressedPageDescriptor> uploadSpan(batch.descriptors.data(),
                                                                                        batch.batchPageCount);
        bool recorded = true;
        if (batch.batchPageCount > 0U) {
            recorded = recordCompressedAtlasUploadCopyPass(device, drainCommands, resources, uploadSpan,
                                                           resources.compressedCpuUploadStagingBytes.get());
        }
        const VirtualTerrainCompressedUploadCommits commits = buildCompressedUploadCommitsUniform(uploadSpan);
        VirtualTerrainTexturingUniforms commitUniforms = baseUniforms;
        commitUniforms.frameAndBudgetParameters = {
            summary.frameIndex,
            virtualTerrainCompressedBatchPageCapacity,
            virtualTerrainControlFlagCompressedAtlas | virtualTerrainControlFlagCommitUploadsOnly,
            batch.batchPageCount << 8U,
        };
        recorded = recorded &&
                   recordPrepareVirtualTerrainPagesPass(drainCommands, pipelines, resources, commitUniforms, commits);

        if (recorded && launchNextBatch) {
            VirtualTerrainTexturingUniforms allocateUniforms = baseUniforms;
            allocateUniforms.frameAndBudgetParameters = {
                summary.frameIndex,
                virtualTerrainCompressedBatchPageCapacity,
                virtualTerrainControlFlagCompressedAtlas,
                0U,
            };
            recorded = recordAllocateVirtualTerrainPagesPass(drainCommands, pipelines, resources, allocateUniforms) &&
                       recordIndirectBakeAndCompressPasses(drainCommands, bakeInputs) &&
                       recordBatchDownloadCopyPass(drainCommands, resources, transferBuffer, true);
        }

        if (!recorded) {
            SDL_CancelGPUCommandBuffer(drainCommands);
            return summary;
        }
        if (!submitCommandBufferAndWait(device, drainCommands)) {
            return summary;
        }
        summary.uploadedPageCount += batch.batchPageCount;

        if (!launchNextBatch) {
            summary.succeeded = true;
            return summary;
        }

        batch = readDownloadedCompressedBatch(device, transferBuffer, resources.compressedCpuUploadStagingBytes.get());
        if (!batch.valid) {
            return summary;
        }
        summary.bakedDirtyPageCount += batch.batchPageCount;
        summary.allocatedPhysicalPages = batch.counterWords[3U];
        summary.evictedPhysicalPages += batch.counterWords[4U];
        summary.pendingBudgetDeferredPages = batch.counterWords[5U];
        if (batch.batchPageCount == 0U) {
            summary.succeeded = true;
            return summary;
        }
    }

    summary.succeeded = true;
    return summary;
}

} // namespace derivean::render::virtualTerrainTexturing::detail
