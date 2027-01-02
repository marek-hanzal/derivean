#pragma once

#include "unified-memory/fn/UploadUnifiedResourcesHelpers.hpp"
#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "virtual-terrain-texturing/fn/VirtualTerrainCompressedBatchHelpers.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingPipelineSet.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingResources.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::render::virtualTerrainTexturing::detail {

struct VirtualTerrainPassRecordInputs {
    SDL_GPUDevice* device = nullptr;
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    bool skipStateStorageBufferUpload = false;
    const VirtualTerrainTexturingUniforms* virtualTerrainUniforms = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUBuffer* resolvedSurfaceBuffer = nullptr;
    VirtualTerrainBakeAndCompressInputs bakeAndCompress{};
    std::span<const VirtualTerrainPendingCompressedPageDescriptor> pendingCompressedUploads{};
    const std::uint8_t* pendingCompressedBlocksBytes = nullptr;
};

[[nodiscard]] inline bool uploadVirtualTerrainStateStorageBuffer(SDL_GPUDevice* device,
                                                                 unifiedMemory::UnifiedMemoryUploadRing* uploadRing,
                                                                 SDL_GPUCommandBuffer* commandBuffer,
                                                                 const VirtualTerrainTexturingResources& resources,
                                                                 const VirtualTerrainTexturingUniforms& uniforms,
                                                                 bool skipUpload) noexcept {
    if (skipUpload) {
        if (uploadRing != nullptr) {
            uploadRing->recordElidedIdenticalBufferUpload(static_cast<std::uint32_t>(sizeof(uniforms)));
        }
        return true;
    }
    return unifiedMemory::uploadBufferViaUnifiedRingOrStaged(device, commandBuffer, resources.stateStorageBuffer, 0U,
                                                             &uniforms, static_cast<std::uint32_t>(sizeof(uniforms)),
                                                             true, uploadRing);
}

[[nodiscard]] inline bool recordVirtualTerrainTexturingGpuPasses(
    const VirtualTerrainPassRecordInputs& inputs) noexcept {
    const VirtualTerrainBakeAndCompressInputs& bakeInputs = inputs.bakeAndCompress;
    if (inputs.device == nullptr || inputs.commandBuffer == nullptr || bakeInputs.pipelines == nullptr ||
        bakeInputs.resources == nullptr || inputs.virtualTerrainUniforms == nullptr ||
        inputs.cameraFrameUniforms == nullptr || bakeInputs.surfaceUniforms == nullptr ||
        bakeInputs.sparseSdfGridUniforms == nullptr || bakeInputs.proceduralPbrCacheUniforms == nullptr ||
        inputs.visibilityDepthBuffer == nullptr || inputs.resolvedSurfaceBuffer == nullptr ||
        bakeInputs.columnContextClipmapBuffer == nullptr || bakeInputs.stackRecipesBuffer == nullptr ||
        bakeInputs.stratigraphyRecordsBuffer == nullptr || bakeInputs.proceduralPbrAlbedoHeightArray == nullptr ||
        bakeInputs.proceduralPbrNormalRoughnessOcclusionArray == nullptr ||
        bakeInputs.proceduralPbrAnisotropicSampler == nullptr || bakeInputs.linearClampSampler == nullptr ||
        bakeInputs.liveMesoBindings.elevationDeltaMetersArray == nullptr ||
        bakeInputs.liveMesoBindings.primaryPhysicalMasksArray == nullptr ||
        bakeInputs.liveMesoBindings.secondaryPhysicalMasksArray == nullptr ||
        bakeInputs.liveMesoBindings.tertiaryPhysicalMasksArray == nullptr) {
        return false;
    }

    const VirtualTerrainTexturingPipelineSet& pipelines = *bakeInputs.pipelines;
    const VirtualTerrainTexturingResources& resources = *bakeInputs.resources;
    if (!uploadVirtualTerrainStateStorageBuffer(inputs.device, inputs.uploadRing, inputs.commandBuffer, resources,
                                                *inputs.virtualTerrainUniforms, inputs.skipStateStorageBufferUpload)) {
        return false;
    }

    // Pass 0: Upload completed GPU-compressed BC7 pages into the physical BC7_RGBA_UNORM atlases before Prepare
    // commits.
    if (!inputs.pendingCompressedUploads.empty() &&
        !recordCompressedAtlasUploadCopyPass(inputs.device, inputs.commandBuffer, resources,
                                             inputs.pendingCompressedUploads, inputs.pendingCompressedBlocksBytes)) {
        return false;
    }

    // Pass 1: Commit newly uploaded BC7 pages to Resident, reset per-frame requests, evict scrolled slots, invalidate.
    const VirtualTerrainCompressedUploadCommits uploadCommits =
        buildCompressedUploadCommitsUniform(inputs.pendingCompressedUploads);
    if (!recordPrepareVirtualTerrainPagesPass(inputs.commandBuffer, pipelines, resources,
                                              *inputs.virtualTerrainUniforms, uploadCommits)) {
        return false;
    }

    // Pass 2: Mark visible terrain virtual pages at deterministic 4x4 sub-sampled cadence.
    {
        const SDL_GPUStorageBufferReadWriteBinding pageTableBinding =
            makePersistentBufferBinding(resources.virtualPageTableBuffer);
        SDL_GPUComputePass* markPass =
            SDL_BeginGPUComputePass(inputs.commandBuffer, nullptr, 0U, &pageTableBinding, 1U);
        if (markPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(markPass, pipelines.markPagesPipeline);
        const std::array<SDL_GPUBuffer*, 2U> readBuffers{{
            inputs.visibilityDepthBuffer,
            inputs.resolvedSurfaceBuffer,
        }};
        SDL_BindGPUComputeStorageBuffers(markPass, 0U, readBuffers.data(), static_cast<Uint32>(readBuffers.size()));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.cameraFrameUniforms,
                                      sizeof(visibilityBuffer::VisibilityCameraFrameUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, bakeInputs.surfaceUniforms,
                                      sizeof(world::PlanetSurfaceUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 2U, inputs.virtualTerrainUniforms,
                                      sizeof(VirtualTerrainTexturingUniforms));
        const std::uint32_t sampledWidth =
            (inputs.cameraFrameUniforms->viewportExtentAndReserved.x + virtualTerrainMarkPixelStride - 1U) /
            virtualTerrainMarkPixelStride;
        const std::uint32_t sampledHeight =
            (inputs.cameraFrameUniforms->viewportExtentAndReserved.y + virtualTerrainMarkPixelStride - 1U) /
            virtualTerrainMarkPixelStride;
        const std::uint32_t markGroupsX =
            (sampledWidth + virtualTerrainMarkThreadGroupSize - 1U) / virtualTerrainMarkThreadGroupSize;
        const std::uint32_t markGroupsY =
            (sampledHeight + virtualTerrainMarkThreadGroupSize - 1U) / virtualTerrainMarkThreadGroupSize;
        SDL_DispatchGPUCompute(markPass, markGroupsX, markGroupsY, 1U);
        SDL_EndGPUComputePass(markPass);
    }

    // Pass 3: Deterministic single-workgroup persistent LRU allocator and indirect bake/compress command emitter.
    if (!recordAllocateVirtualTerrainPagesPass(inputs.commandBuffer, pipelines, resources,
                                               *inputs.virtualTerrainUniforms)) {
        return false;
    }

    // Pass 4 & Pass 5: Indirect dirty-page baking (+ indirect 1-pass BC7 GPU compression; 0 workgroups when warm!).
    return recordIndirectBakeAndCompressPasses(inputs.commandBuffer, bakeInputs);
}

} // namespace derivean::render::virtualTerrainTexturing::detail
