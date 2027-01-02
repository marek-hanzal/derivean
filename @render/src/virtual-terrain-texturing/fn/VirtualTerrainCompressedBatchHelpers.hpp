// Cohesive shared SVT GPU compute/copy pass helpers (366 lines): single canonical implementation of horizontally
// coalesced BC7 compressed atlas uploads, Prepare/Allocate/Bake+Compress indirect dispatches, and batch DMA downloads
// shared across normal frames and synchronous cold-start draining with zero code duplication.
#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrCacheUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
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

struct VirtualTerrainBakeAndCompressInputs {
    const VirtualTerrainTexturingPipelineSet* pipelines = nullptr;
    const VirtualTerrainTexturingResources* resources = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    const terrain::sparseSdf::SparseSdfGridUniforms* sparseSdfGridUniforms = nullptr;
    const proceduralPbrCache::ProceduralPbrCacheUniforms* proceduralPbrCacheUniforms = nullptr;
    terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoBindings{};
    SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
    SDL_GPUBuffer* stackRecipesBuffer = nullptr;
    SDL_GPUBuffer* stratigraphyRecordsBuffer = nullptr;
    SDL_GPUTexture* proceduralPbrAlbedoHeightArray = nullptr;
    SDL_GPUTexture* proceduralPbrNormalRoughnessOcclusionArray = nullptr;
    SDL_GPUSampler* proceduralPbrAnisotropicSampler = nullptr;
    SDL_GPUSampler* linearClampSampler = nullptr;
};

[[nodiscard]] inline SDL_GPUStorageBufferReadWriteBinding makePersistentBufferBinding(
    SDL_GPUBuffer* bufferHandle) noexcept {
    return SDL_GPUStorageBufferReadWriteBinding{bufferHandle, false, 0U, 0U, 0U};
}

[[nodiscard]] inline VirtualTerrainCompressedUploadCommits buildCompressedUploadCommitsUniform(
    std::span<const VirtualTerrainPendingCompressedPageDescriptor> pendingDescriptors) noexcept {
    VirtualTerrainCompressedUploadCommits commits{};
    const std::uint32_t commitCount = static_cast<std::uint32_t>(
        std::min<std::size_t>(pendingDescriptors.size(), virtualTerrainMaximumCompressedUploadCommits));
    for (std::uint32_t index = 0U; index < commitCount; ++index) {
        const VirtualTerrainPendingCompressedPageDescriptor& descriptor = pendingDescriptors[index];
        const std::uint32_t physicalPageIndex =
            descriptor.physicalTileRow * virtualTerrainPhysicalAtlasColumns + descriptor.physicalTileColumn;
        commits.committedPages[index] = {
            descriptor.virtualSlotIndex,
            physicalPageIndex,
            descriptor.jobFrameIndex,
            0U,
        };
    }
    return commits;
}

[[nodiscard]] inline bool recordCompressedAtlasUploadCopyPass(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, const VirtualTerrainTexturingResources& resources,
    std::span<const VirtualTerrainPendingCompressedPageDescriptor> pendingDescriptors,
    const std::uint8_t* compressedBlocksBytes) noexcept {
    if (pendingDescriptors.empty()) {
        return true;
    }
    if (device == nullptr || commandBuffer == nullptr || !resources.compressedAtlasEnabled ||
        resources.compressedUploadTransferBuffer == nullptr || compressedBlocksBytes == nullptr) {
        return false;
    }
    const std::uint32_t uploadCount = static_cast<std::uint32_t>(
        std::min<std::size_t>(pendingDescriptors.size(), virtualTerrainMaximumCompressedUploadCommits));

    // Sort pending pages by (row, column, originalIndex) on the stack so horizontally contiguous physical atlas runs
    // coalesce into a single SDL_UploadToGPUTexture blit per run and atlas (cutting driver blit allocations up to 8x).
    std::array<std::uint32_t, virtualTerrainMaximumCompressedUploadCommits> sortedOrder{};
    for (std::uint32_t index = 0U; index < uploadCount; ++index) {
        sortedOrder[index] = index;
    }
    std::sort(sortedOrder.begin(), sortedOrder.begin() + static_cast<std::ptrdiff_t>(uploadCount),
              [&](std::uint32_t leftIndex, std::uint32_t rightIndex) noexcept {
                  const VirtualTerrainPendingCompressedPageDescriptor& left = pendingDescriptors[leftIndex];
                  const VirtualTerrainPendingCompressedPageDescriptor& right = pendingDescriptors[rightIndex];
                  if (left.physicalTileRow != right.physicalTileRow) {
                      return left.physicalTileRow < right.physicalTileRow;
                  }
                  if (left.physicalTileColumn != right.physicalTileColumn) {
                      return left.physicalTileColumn < right.physicalTileColumn;
                  }
                  return leftIndex < rightIndex;
              });

    struct CoalescedCompressedUploadRegion {
        std::uint32_t transferByteOffset = 0U;
        std::uint32_t atlasIndex = 0U;
        std::uint32_t destinationX = 0U;
        std::uint32_t destinationY = 0U;
        std::uint32_t widthTexels = 0U;
    };

    std::array<CoalescedCompressedUploadRegion, virtualTerrainMaximumCompressedUploadCommits * 2U> uploadRegions{};
    std::uint32_t uploadRegionCount = 0U;

    auto* const mappedBytes =
        static_cast<std::uint8_t*>(SDL_MapGPUTransferBuffer(device, resources.compressedUploadTransferBuffer, true));
    if (mappedBytes == nullptr) {
        return false;
    }

    constexpr std::uint32_t blockRowBytes = virtualTerrainPageBlocksPerSide * virtualTerrainBc7BlockSizeBytes;
    std::uint32_t transferWriteOffsetBytes = 0U;
    std::uint32_t cursor = 0U;
    while (cursor < uploadCount) {
        const VirtualTerrainPendingCompressedPageDescriptor& firstDescriptor = pendingDescriptors[sortedOrder[cursor]];
        const std::uint32_t runRow = firstDescriptor.physicalTileRow;
        const std::uint32_t runStartColumn = firstDescriptor.physicalTileColumn;
        std::uint32_t runLength = 1U;
        while (cursor + runLength < uploadCount) {
            const VirtualTerrainPendingCompressedPageDescriptor& nextDescriptor =
                pendingDescriptors[sortedOrder[cursor + runLength]];
            if (nextDescriptor.physicalTileRow != runRow ||
                nextDescriptor.physicalTileColumn != runStartColumn + runLength) {
                break;
            }
            ++runLength;
        }

        const std::uint32_t runBytesPerAtlas = runLength * virtualTerrainCompressedPageBytes;
        const std::uint32_t destinationX = runStartColumn * virtualTerrainPageResolutionTexels;
        const std::uint32_t destinationY = runRow * virtualTerrainPageResolutionTexels;
        const std::uint32_t runWidthTexels = runLength * virtualTerrainPageResolutionTexels;

        for (std::uint32_t atlasIndex = 0U; atlasIndex < 2U; ++atlasIndex) {
            std::uint8_t* const destinationBase = mappedBytes + transferWriteOffsetBytes;
            if (runLength == 1U) {
                const std::size_t sourceOffset =
                    (static_cast<std::size_t>(sortedOrder[cursor]) * 2ULL + static_cast<std::size_t>(atlasIndex)) *
                    static_cast<std::size_t>(virtualTerrainCompressedPageBytes);
                std::memcpy(destinationBase, compressedBlocksBytes + sourceOffset, virtualTerrainCompressedPageBytes);
            } else {
                const std::size_t destinationRowStrideBytes =
                    static_cast<std::size_t>(runLength) * static_cast<std::size_t>(blockRowBytes);
                for (std::uint32_t blockRowIndex = 0U; blockRowIndex < virtualTerrainPageBlocksPerSide;
                     ++blockRowIndex) {
                    std::uint8_t* const destinationRow =
                        destinationBase + static_cast<std::size_t>(blockRowIndex) * destinationRowStrideBytes;
                    const std::size_t sourceBlockRowOffset =
                        static_cast<std::size_t>(blockRowIndex) * static_cast<std::size_t>(blockRowBytes);
                    for (std::uint32_t pageOffset = 0U; pageOffset < runLength; ++pageOffset) {
                        const std::size_t sourcePageOffset =
                            (static_cast<std::size_t>(sortedOrder[cursor + pageOffset]) * 2ULL +
                             static_cast<std::size_t>(atlasIndex)) *
                            static_cast<std::size_t>(virtualTerrainCompressedPageBytes);
                        std::memcpy(destinationRow +
                                        static_cast<std::size_t>(pageOffset) * static_cast<std::size_t>(blockRowBytes),
                                    compressedBlocksBytes + sourcePageOffset + sourceBlockRowOffset, blockRowBytes);
                    }
                }
            }
            uploadRegions[uploadRegionCount++] = CoalescedCompressedUploadRegion{
                .transferByteOffset = transferWriteOffsetBytes,
                .atlasIndex = atlasIndex,
                .destinationX = destinationX,
                .destinationY = destinationY,
                .widthTexels = runWidthTexels,
            };
            transferWriteOffsetBytes += runBytesPerAtlas;
        }
        cursor += runLength;
    }
    SDL_UnmapGPUTransferBuffer(device, resources.compressedUploadTransferBuffer);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTexture*, 2U> targetAtlases{{
        resources.albedoRoughnessAtlasTexture,
        resources.normalDetailAtlasTexture,
    }};
    for (std::uint32_t regionIndex = 0U; regionIndex < uploadRegionCount; ++regionIndex) {
        const CoalescedCompressedUploadRegion& region = uploadRegions[regionIndex];
        const SDL_GPUTextureTransferInfo transferInfo{
            .transfer_buffer = resources.compressedUploadTransferBuffer,
            .offset = region.transferByteOffset,
            .pixels_per_row = region.widthTexels,
            .rows_per_layer = virtualTerrainPageResolutionTexels,
        };
        const SDL_GPUTextureRegion destinationRegion{
            .texture = targetAtlases[region.atlasIndex],
            .mip_level = 0U,
            .layer = 0U,
            .x = region.destinationX,
            .y = region.destinationY,
            .z = 0U,
            .w = region.widthTexels,
            .h = virtualTerrainPageResolutionTexels,
            .d = 1U,
        };
        SDL_UploadToGPUTexture(copyPass, &transferInfo, &destinationRegion, false);
    }
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

[[nodiscard]] inline bool recordPrepareVirtualTerrainPagesPass(
    SDL_GPUCommandBuffer* commandBuffer, const VirtualTerrainTexturingPipelineSet& pipelines,
    const VirtualTerrainTexturingResources& resources, const VirtualTerrainTexturingUniforms& uniforms,
    const VirtualTerrainCompressedUploadCommits& uploadCommits) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 4U> writeBindings{{
        makePersistentBufferBinding(resources.virtualPageTableBuffer),
        makePersistentBufferBinding(resources.virtualPageGlobalCoordinatesBuffer),
        makePersistentBufferBinding(resources.physicalPageMetadataBuffer),
        makePersistentBufferBinding(resources.indirectDispatchAndCountersBuffer),
    }};
    SDL_GPUComputePass* preparePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(),
                                                              static_cast<Uint32>(writeBindings.size()));
    if (preparePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(preparePass, pipelines.preparePagesPipeline);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(VirtualTerrainTexturingUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &uploadCommits, sizeof(VirtualTerrainCompressedUploadCommits));
    const std::uint32_t groupCount = (virtualTerrainTotalVirtualPageCount + virtualTerrainPrepareThreadGroupSize - 1U) /
                                     virtualTerrainPrepareThreadGroupSize;
    SDL_DispatchGPUCompute(preparePass, groupCount, 1U, 1U);
    SDL_EndGPUComputePass(preparePass);
    return true;
}

[[nodiscard]] inline bool recordAllocateVirtualTerrainPagesPass(
    SDL_GPUCommandBuffer* commandBuffer, const VirtualTerrainTexturingPipelineSet& pipelines,
    const VirtualTerrainTexturingResources& resources, const VirtualTerrainTexturingUniforms& uniforms) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> writeBindings{{
        makePersistentBufferBinding(resources.virtualPageTableBuffer),
        makePersistentBufferBinding(resources.virtualPageGlobalCoordinatesBuffer),
        makePersistentBufferBinding(resources.physicalPageMetadataBuffer),
        makePersistentBufferBinding(resources.dirtyPageWorkListBuffer),
        makePersistentBufferBinding(resources.indirectDispatchAndCountersBuffer),
    }};
    SDL_GPUComputePass* allocatePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(),
                                                               static_cast<Uint32>(writeBindings.size()));
    if (allocatePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(allocatePass, pipelines.allocatePagesPipeline);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(VirtualTerrainTexturingUniforms));
    SDL_DispatchGPUCompute(allocatePass, 1U, 1U, 1U);
    SDL_EndGPUComputePass(allocatePass);
    return true;
}

[[nodiscard]] inline bool recordIndirectBakeAndCompressPasses(
    SDL_GPUCommandBuffer* commandBuffer, const VirtualTerrainBakeAndCompressInputs& inputs) noexcept {
    const VirtualTerrainTexturingPipelineSet& pipelines = *inputs.pipelines;
    const VirtualTerrainTexturingResources& resources = *inputs.resources;
    SDL_GPUTexture* const targetAlbedoRoughness = resources.compressedAtlasEnabled
                                                      ? resources.scratchAlbedoRoughnessTexture
                                                      : resources.albedoRoughnessAtlasTexture;
    SDL_GPUTexture* const targetNormalDetail =
        resources.compressedAtlasEnabled ? resources.scratchNormalDetailTexture : resources.normalDetailAtlasTexture;

    const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> atlasWriteBindings{{
        SDL_GPUStorageTextureReadWriteBinding{.texture = targetAlbedoRoughness, .mip_level = 0U, .layer = 0U},
        SDL_GPUStorageTextureReadWriteBinding{.texture = targetNormalDetail, .mip_level = 0U, .layer = 0U},
    }};
    SDL_GPUComputePass* bakePass = SDL_BeginGPUComputePass(commandBuffer, atlasWriteBindings.data(),
                                                           static_cast<Uint32>(atlasWriteBindings.size()), nullptr, 0U);
    if (bakePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(bakePass, pipelines.bakeDirtyPagesPipeline);
    SDL_GPUSampler* const mesoSampler = inputs.liveMesoBindings.linearClampSampler != nullptr
                                            ? inputs.liveMesoBindings.linearClampSampler
                                            : inputs.linearClampSampler;
    const std::array<SDL_GPUTextureSamplerBinding, 6U> samplers{{
        {inputs.proceduralPbrAlbedoHeightArray, inputs.proceduralPbrAnisotropicSampler},
        {inputs.proceduralPbrNormalRoughnessOcclusionArray, inputs.proceduralPbrAnisotropicSampler},
        {inputs.liveMesoBindings.elevationDeltaMetersArray, mesoSampler},
        {inputs.liveMesoBindings.primaryPhysicalMasksArray, mesoSampler},
        {inputs.liveMesoBindings.secondaryPhysicalMasksArray, mesoSampler},
        {inputs.liveMesoBindings.tertiaryPhysicalMasksArray, mesoSampler},
    }};
    SDL_BindGPUComputeSamplers(bakePass, 0U, samplers.data(), static_cast<Uint32>(samplers.size()));
    const std::array<SDL_GPUBuffer*, 4U> readBuffers{{
        resources.dirtyPageWorkListBuffer,
        inputs.columnContextClipmapBuffer,
        inputs.stackRecipesBuffer,
        inputs.stratigraphyRecordsBuffer,
    }};
    SDL_BindGPUComputeStorageBuffers(bakePass, 0U, readBuffers.data(), static_cast<Uint32>(readBuffers.size()));
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, inputs.surfaceUniforms, sizeof(world::PlanetSurfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, inputs.sparseSdfGridUniforms,
                                  sizeof(terrain::sparseSdf::SparseSdfGridUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &inputs.liveMesoBindings.uniforms,
                                  sizeof(inputs.liveMesoBindings.uniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 3U, inputs.proceduralPbrCacheUniforms,
                                  sizeof(proceduralPbrCache::ProceduralPbrCacheUniforms));
    device::dispatchGpuComputeIndirect(bakePass, resources.indirectDispatchAndCountersBuffer,
                                       virtualTerrainBakeIndirectDispatchByteOffset);
    SDL_EndGPUComputePass(bakePass);

    if (!resources.compressedAtlasEnabled) {
        return true;
    }

    const SDL_GPUStorageBufferReadWriteBinding compressedWriteBinding =
        makePersistentBufferBinding(resources.compressedBlocksBuffer);
    SDL_GPUComputePass* compressPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &compressedWriteBinding, 1U);
    if (compressPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(compressPass, pipelines.compressDirtyPagesBc7Pipeline);
    const std::array<SDL_GPUTexture*, 2U> scratchReadTextures{{
        resources.scratchAlbedoRoughnessTexture,
        resources.scratchNormalDetailTexture,
    }};
    SDL_BindGPUComputeStorageTextures(compressPass, 0U, scratchReadTextures.data(),
                                      static_cast<Uint32>(scratchReadTextures.size()));
    device::dispatchGpuComputeIndirect(compressPass, resources.indirectDispatchAndCountersBuffer,
                                       virtualTerrainCompressIndirectDispatchByteOffset);
    SDL_EndGPUComputePass(compressPass);
    return true;
}

[[nodiscard]] inline bool recordBatchDownloadCopyPass(SDL_GPUCommandBuffer* commandBuffer,
                                                      const VirtualTerrainTexturingResources& resources,
                                                      SDL_GPUTransferBuffer* destinationTransferBuffer,
                                                      bool includeCompressedBatch) noexcept {
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUBufferRegion countersRegion{
        .buffer = resources.indirectDispatchAndCountersBuffer,
        .offset = 0U,
        .size = virtualTerrainCounterWordCount * sizeof(std::uint32_t),
    };
    const SDL_GPUTransferBufferLocation countersDestination{
        .transfer_buffer = destinationTransferBuffer,
        .offset = virtualTerrainDownloadCountersByteOffset,
    };
    SDL_DownloadFromGPUBuffer(copyPass, &countersRegion, &countersDestination);

    if (includeCompressedBatch && resources.compressedAtlasEnabled) {
        const SDL_GPUBufferRegion blocksRegion{
            .buffer = resources.compressedBlocksBuffer,
            .offset = 0U,
            .size = virtualTerrainCompressedBatchBlocksBytes,
        };
        const SDL_GPUTransferBufferLocation blocksDestination{
            .transfer_buffer = destinationTransferBuffer,
            .offset = virtualTerrainDownloadBlocksByteOffset,
        };
        SDL_DownloadFromGPUBuffer(copyPass, &blocksRegion, &blocksDestination);
    }

    SDL_EndGPUCopyPass(copyPass);
    return true;
}

} // namespace derivean::render::virtualTerrainTexturing::detail
