#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "meso-evolution/schema/LiveMesoSurfaceTilePoolBindings.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "procedural-pbr-cache/schema/ProceduralPbrCacheUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "unified-memory/fn/UploadUnifiedResourcesHelpers.hpp"
#include "virtual-terrain-texturing/constant/VirtualTerrainTexturingConstants.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingPipelineSet.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingResources.hpp"
#include "virtual-terrain-texturing/schema/VirtualTerrainTexturingUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstring>

namespace derivean::render::virtualTerrainTexturing::detail {

struct VirtualTerrainPassRecordInputs {
    SDL_GPUDevice* device = nullptr;
    unifiedMemory::UnifiedMemoryUploadRing* uploadRing = nullptr;
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    bool skipStateStorageBufferUpload = false;
    const VirtualTerrainTexturingPipelineSet* pipelines = nullptr;
    const VirtualTerrainTexturingResources* resources = nullptr;
    const VirtualTerrainTexturingUniforms* virtualTerrainUniforms = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    const terrain::sparseSdf::SparseSdfGridUniforms* sparseSdfGridUniforms = nullptr;
    const proceduralPbrCache::ProceduralPbrCacheUniforms* proceduralPbrCacheUniforms = nullptr;
    terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings liveMesoBindings{};
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUBuffer* resolvedSurfaceBuffer = nullptr;
    SDL_GPUBuffer* columnContextClipmapBuffer = nullptr;
    SDL_GPUBuffer* stackRecipesBuffer = nullptr;
    SDL_GPUBuffer* stratigraphyRecordsBuffer = nullptr;
    SDL_GPUTexture* proceduralPbrAlbedoHeightArray = nullptr;
    SDL_GPUTexture* proceduralPbrNormalRoughnessOcclusionArray = nullptr;
    SDL_GPUSampler* proceduralPbrAnisotropicSampler = nullptr;
    SDL_GPUSampler* linearClampSampler = nullptr;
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
    if (inputs.device == nullptr || inputs.commandBuffer == nullptr || inputs.pipelines == nullptr ||
        inputs.resources == nullptr || inputs.virtualTerrainUniforms == nullptr ||
        inputs.cameraFrameUniforms == nullptr || inputs.surfaceUniforms == nullptr ||
        inputs.sparseSdfGridUniforms == nullptr || inputs.proceduralPbrCacheUniforms == nullptr ||
        inputs.visibilityDepthBuffer == nullptr || inputs.resolvedSurfaceBuffer == nullptr ||
        inputs.columnContextClipmapBuffer == nullptr || inputs.stackRecipesBuffer == nullptr ||
        inputs.stratigraphyRecordsBuffer == nullptr || inputs.proceduralPbrAlbedoHeightArray == nullptr ||
        inputs.proceduralPbrNormalRoughnessOcclusionArray == nullptr ||
        inputs.proceduralPbrAnisotropicSampler == nullptr || inputs.linearClampSampler == nullptr ||
        inputs.liveMesoBindings.elevationDeltaMetersArray == nullptr ||
        inputs.liveMesoBindings.primaryPhysicalMasksArray == nullptr ||
        inputs.liveMesoBindings.secondaryPhysicalMasksArray == nullptr ||
        inputs.liveMesoBindings.tertiaryPhysicalMasksArray == nullptr) {
        return false;
    }

    const VirtualTerrainTexturingPipelineSet& pipelines = *inputs.pipelines;
    const VirtualTerrainTexturingResources& resources = *inputs.resources;
    if (!uploadVirtualTerrainStateStorageBuffer(inputs.device, inputs.uploadRing, inputs.commandBuffer, resources,
                                                *inputs.virtualTerrainUniforms, inputs.skipStateStorageBufferUpload)) {
        return false;
    }

    const auto persistentBufferBinding = [](SDL_GPUBuffer* bufferHandle) noexcept {
        return SDL_GPUStorageBufferReadWriteBinding{bufferHandle, false, 0U, 0U, 0U};
    };

    // Pass 1: Reset per-frame request flags, evict scrolled-out toroidal slots, and process regional invalidations.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 4U> writeBindings{{
            persistentBufferBinding(resources.virtualPageTableBuffer),
            persistentBufferBinding(resources.virtualPageGlobalCoordinatesBuffer),
            persistentBufferBinding(resources.physicalPageMetadataBuffer),
            persistentBufferBinding(resources.indirectDispatchAndCountersBuffer),
        }};
        SDL_GPUComputePass* preparePass = SDL_BeginGPUComputePass(
            inputs.commandBuffer, nullptr, 0U, writeBindings.data(), static_cast<Uint32>(writeBindings.size()));
        if (preparePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(preparePass, pipelines.preparePagesPipeline);
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.virtualTerrainUniforms,
                                      sizeof(VirtualTerrainTexturingUniforms));
        const std::uint32_t groupCount =
            (virtualTerrainTotalVirtualPageCount + virtualTerrainPrepareThreadGroupSize - 1U) /
            virtualTerrainPrepareThreadGroupSize;
        SDL_DispatchGPUCompute(preparePass, groupCount, 1U, 1U);
        SDL_EndGPUComputePass(preparePass);
    }

    // Pass 2: Mark visible terrain virtual pages at deterministic 4x4 sub-sampled cadence.
    {
        const SDL_GPUStorageBufferReadWriteBinding pageTableBinding =
            persistentBufferBinding(resources.virtualPageTableBuffer);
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
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, inputs.surfaceUniforms,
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

    // Pass 3: Deterministic single-workgroup persistent LRU allocator and indirect bake command emitter.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> writeBindings{{
            persistentBufferBinding(resources.virtualPageTableBuffer),
            persistentBufferBinding(resources.virtualPageGlobalCoordinatesBuffer),
            persistentBufferBinding(resources.physicalPageMetadataBuffer),
            persistentBufferBinding(resources.dirtyPageWorkListBuffer),
            persistentBufferBinding(resources.indirectDispatchAndCountersBuffer),
        }};
        SDL_GPUComputePass* allocatePass = SDL_BeginGPUComputePass(
            inputs.commandBuffer, nullptr, 0U, writeBindings.data(), static_cast<Uint32>(writeBindings.size()));
        if (allocatePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(allocatePass, pipelines.allocatePagesPipeline);
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.virtualTerrainUniforms,
                                      sizeof(VirtualTerrainTexturingUniforms));
        SDL_DispatchGPUCompute(allocatePass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(allocatePass);
    }

    // Pass 4: Indirect compute baking of ONLY dirty 128x128 border-padded pages (0 workgroups when warm!).
    {
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> atlasWriteBindings{{
            SDL_GPUStorageTextureReadWriteBinding{
                .texture = resources.albedoRoughnessAtlasTexture,
                .mip_level = 0U,
                .layer = 0U,
                .cycle = false,
                .padding1 = 0U,
                .padding2 = 0U,
                .padding3 = 0U,
            },
            SDL_GPUStorageTextureReadWriteBinding{
                .texture = resources.normalDetailAtlasTexture,
                .mip_level = 0U,
                .layer = 0U,
                .cycle = false,
                .padding1 = 0U,
                .padding2 = 0U,
                .padding3 = 0U,
            },
        }};
        SDL_GPUComputePass* bakePass =
            SDL_BeginGPUComputePass(inputs.commandBuffer, atlasWriteBindings.data(),
                                    static_cast<Uint32>(atlasWriteBindings.size()), nullptr, 0U);
        if (bakePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(bakePass, pipelines.bakeDirtyPagesPipeline);
        SDL_GPUSampler* mesoSampler = inputs.liveMesoBindings.linearClampSampler != nullptr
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
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.surfaceUniforms,
                                      sizeof(world::PlanetSurfaceUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, inputs.sparseSdfGridUniforms,
                                      sizeof(terrain::sparseSdf::SparseSdfGridUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 2U, &inputs.liveMesoBindings.uniforms,
                                      sizeof(inputs.liveMesoBindings.uniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 3U, inputs.proceduralPbrCacheUniforms,
                                      sizeof(proceduralPbrCache::ProceduralPbrCacheUniforms));
        device::dispatchGpuComputeIndirect(bakePass, resources.indirectDispatchAndCountersBuffer,
                                           virtualTerrainBakeIndirectDispatchByteOffset);
        SDL_EndGPUComputePass(bakePass);
    }

    return true;
}

} // namespace derivean::render::virtualTerrainTexturing::detail
