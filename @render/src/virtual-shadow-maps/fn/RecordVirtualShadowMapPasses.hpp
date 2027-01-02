#pragma once

#include "device/fn/GpuCommandCounters.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "virtual-shadow-maps/constant/VirtualShadowMapConstants.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapPipelineSet.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapResources.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapUniforms.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>

namespace derivean::render::virtualShadowMaps::detail {

struct VirtualShadowPassRecordInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    const VirtualShadowMapPipelineSet* pipelines = nullptr;
    const VirtualShadowMapResources* resources = nullptr;
    const VirtualShadowMapUniforms* virtualShadowUniforms = nullptr;
    const visibilityBuffer::VisibilityCameraFrameUniforms* cameraFrameUniforms = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    SDL_GPUBuffer* visibilityDepthBuffer = nullptr;
    SDL_GPUBuffer* adaptiveTerrainPatchVerticesBuffer = nullptr;
    SDL_GPUBuffer* adaptiveTerrainPatchQuantizationBoundsBuffer = nullptr;
    SDL_GPUBuffer* adaptiveTerrainQuadtreeCountersBuffer = nullptr;
    SDL_GPUBuffer* adaptiveTerrainStaticPatchIndexBuffer = nullptr;
    bool clearEntirePhysicalAtlasOnce = false;
    bool skipEmptyShadowRenderPass = false;
};

[[nodiscard]] inline bool recordVirtualShadowMapComputePasses(const VirtualShadowPassRecordInputs& inputs) noexcept {
    if (inputs.commandBuffer == nullptr || inputs.pipelines == nullptr || inputs.resources == nullptr ||
        inputs.virtualShadowUniforms == nullptr || inputs.cameraFrameUniforms == nullptr ||
        inputs.surfaceUniforms == nullptr || inputs.visibilityDepthBuffer == nullptr ||
        inputs.adaptiveTerrainPatchVerticesBuffer == nullptr ||
        inputs.adaptiveTerrainPatchQuantizationBoundsBuffer == nullptr ||
        inputs.adaptiveTerrainQuadtreeCountersBuffer == nullptr ||
        inputs.adaptiveTerrainStaticPatchIndexBuffer == nullptr) {
        return false;
    }

    const VirtualShadowMapPipelineSet& pipelines = *inputs.pipelines;
    const VirtualShadowMapResources& resources = *inputs.resources;
    const auto makePersistentWriteBinding = [](SDL_GPUBuffer* buffer) noexcept {
        return SDL_GPUStorageBufferReadWriteBinding{
            .buffer = buffer,
            .cycle = false,
            .padding1 = 0U,
            .padding2 = 0U,
            .padding3 = 0U,
        };
    };

    // Pass 1: Prepare page table, evict scrolled-out toroidal slots, apply full/regional invalidations.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 4U> writeBindings{{
            makePersistentWriteBinding(resources.virtualPageTableBuffer),
            makePersistentWriteBinding(resources.virtualPageGlobalCoordinatesBuffer),
            makePersistentWriteBinding(resources.physicalPageMetadataBuffer),
            makePersistentWriteBinding(resources.indirectDrawAndCountersBuffer),
        }};
        SDL_GPUComputePass* preparePass = SDL_BeginGPUComputePass(
            inputs.commandBuffer, nullptr, 0U, writeBindings.data(), static_cast<Uint32>(writeBindings.size()));
        if (preparePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(preparePass, pipelines.preparePagesPipeline);
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.virtualShadowUniforms,
                                      sizeof(VirtualShadowMapUniforms));
        const std::uint32_t prepareGroupCount =
            (virtualShadowTotalVirtualPageCount + virtualShadowPrepareThreadGroupSize - 1U) /
            virtualShadowPrepareThreadGroupSize;
        SDL_DispatchGPUCompute(preparePass, prepareGroupCount, 1U, 1U);
        SDL_EndGPUComputePass(preparePass);
    }

    // Pass 2: Mark visible virtual shadow pages directly from Reverse-Z visibilityDepthBuffer.
    {
        const SDL_GPUStorageBufferReadWriteBinding writeBinding =
            makePersistentWriteBinding(resources.virtualPageTableBuffer);
        SDL_GPUComputePass* markPass = SDL_BeginGPUComputePass(inputs.commandBuffer, nullptr, 0U, &writeBinding, 1U);
        if (markPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(markPass, pipelines.markPagesPipeline);
        SDL_BindGPUComputeStorageBuffers(markPass, 0U, &inputs.visibilityDepthBuffer, 1U);
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.cameraFrameUniforms,
                                      sizeof(visibilityBuffer::VisibilityCameraFrameUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, inputs.surfaceUniforms,
                                      sizeof(world::PlanetSurfaceUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 2U, inputs.virtualShadowUniforms,
                                      sizeof(VirtualShadowMapUniforms));
        const std::uint32_t viewportWidthPixels = inputs.cameraFrameUniforms->viewportExtentAndReserved.x;
        const std::uint32_t viewportHeightPixels = inputs.cameraFrameUniforms->viewportExtentAndReserved.y;
        const std::uint32_t markGroupsX =
            (viewportWidthPixels + virtualShadowMarkThreadGroupSize - 1U) / virtualShadowMarkThreadGroupSize;
        const std::uint32_t markGroupsY =
            (viewportHeightPixels + virtualShadowMarkThreadGroupSize - 1U) / virtualShadowMarkThreadGroupSize;
        SDL_DispatchGPUCompute(markPass, markGroupsX, markGroupsY, 1U);
        SDL_EndGPUComputePass(markPass);
    }

    // Pass 3: Deterministic single-workgroup persistent LRU page allocator & indirect command emitter.
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> writeBindings{{
            makePersistentWriteBinding(resources.virtualPageTableBuffer),
            makePersistentWriteBinding(resources.virtualPageGlobalCoordinatesBuffer),
            makePersistentWriteBinding(resources.physicalPageMetadataBuffer),
            makePersistentWriteBinding(resources.dirtyPageWorkListBuffer),
            makePersistentWriteBinding(resources.indirectDrawAndCountersBuffer),
        }};
        SDL_GPUComputePass* allocatePass = SDL_BeginGPUComputePass(
            inputs.commandBuffer, nullptr, 0U, writeBindings.data(), static_cast<Uint32>(writeBindings.size()));
        if (allocatePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(allocatePass, pipelines.allocatePagesPipeline);
        VirtualShadowMapUniforms allocateUniforms = *inputs.virtualShadowUniforms;
        if (inputs.skipEmptyShadowRenderPass) {
            allocateUniforms.frameAndBudgetParameters.y = 0U;
        }
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, &allocateUniforms, sizeof(VirtualShadowMapUniforms));
        SDL_DispatchGPUCompute(allocatePass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(allocatePass);
    }

    if (inputs.skipEmptyShadowRenderPass) {
        return true;
    }

    // Pass 4: Indirect per-dirty-page terrain patch culling (0 workgroups dispatched on steady cached frames!).
    {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> writeBindings{{
            makePersistentWriteBinding(resources.patchPageDrawPairsBuffer),
            makePersistentWriteBinding(resources.indirectDrawAndCountersBuffer),
        }};
        SDL_GPUComputePass* cullPass = SDL_BeginGPUComputePass(inputs.commandBuffer, nullptr, 0U, writeBindings.data(),
                                                               static_cast<Uint32>(writeBindings.size()));
        if (cullPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(cullPass, pipelines.cullAdaptivePatchesPipeline);
        const std::array<SDL_GPUBuffer*, 4U> readBuffers{{
            resources.dirtyPageWorkListBuffer,
            inputs.adaptiveTerrainPatchVerticesBuffer,
            inputs.adaptiveTerrainPatchQuantizationBoundsBuffer,
            inputs.adaptiveTerrainQuadtreeCountersBuffer,
        }};
        SDL_BindGPUComputeStorageBuffers(cullPass, 0U, readBuffers.data(), static_cast<Uint32>(readBuffers.size()));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 0U, inputs.virtualShadowUniforms,
                                      sizeof(VirtualShadowMapUniforms));
        SDL_PushGPUComputeUniformData(inputs.commandBuffer, 1U, inputs.surfaceUniforms,
                                      sizeof(world::PlanetSurfaceUniforms));
        SDL_DispatchGPUComputeIndirect(cullPass, resources.indirectDrawAndCountersBuffer,
                                       virtualShadowCullIndirectDispatchByteOffset);
        SDL_EndGPUComputePass(cullPass);
    }

    return true;
}

[[nodiscard]] inline bool recordVirtualShadowMapRasterPass(const VirtualShadowPassRecordInputs& inputs) noexcept {
    if (inputs.skipEmptyShadowRenderPass) {
        return true;
    }
    if (inputs.commandBuffer == nullptr || inputs.pipelines == nullptr || inputs.resources == nullptr ||
        inputs.virtualShadowUniforms == nullptr || inputs.surfaceUniforms == nullptr ||
        inputs.adaptiveTerrainPatchVerticesBuffer == nullptr ||
        inputs.adaptiveTerrainPatchQuantizationBoundsBuffer == nullptr ||
        inputs.adaptiveTerrainStaticPatchIndexBuffer == nullptr) {
        return false;
    }
    const VirtualShadowMapPipelineSet& pipelines = *inputs.pipelines;
    const VirtualShadowMapResources& resources = *inputs.resources;

    // Pass 5: Single depth-only render pass over persistent 4096x4096 D32_FLOAT physical page pool:
    //   5a. Indirect depth clear of ONLY dirty 128x128 tiles (0 instances on warm frames).
    //   5b. Indirect terrain depth rasterization of ONLY culled dirty-page patch pairs (0 instances on warm frames).
    {
        const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
            .texture = resources.physicalPagePoolTexture,
            .clear_depth = 1.0f,
            .load_op = inputs.clearEntirePhysicalAtlasOnce ? SDL_GPU_LOADOP_CLEAR : SDL_GPU_LOADOP_LOAD,
            .store_op = SDL_GPU_STOREOP_STORE,
            .stencil_load_op = SDL_GPU_LOADOP_DONT_CARE,
            .stencil_store_op = SDL_GPU_STOREOP_DONT_CARE,
            .cycle = false,
            .clear_stencil = 0U,
            .mip_level = 0U,
            .layer = 0U,
        };
        SDL_GPURenderPass* shadowRenderPass =
            SDL_BeginGPURenderPass(inputs.commandBuffer, nullptr, 0U, &depthTargetInformation);
        if (shadowRenderPass == nullptr) {
            return false;
        }
        const SDL_GPUViewport atlasViewport{
            .x = 0.0f,
            .y = 0.0f,
            .w = static_cast<float>(virtualShadowPhysicalAtlasResolutionTexels),
            .h = static_cast<float>(virtualShadowPhysicalAtlasResolutionTexels),
            .min_depth = 0.0f,
            .max_depth = 1.0f,
        };
        SDL_SetGPUViewport(shadowRenderPass, &atlasViewport);

        SDL_BindGPUGraphicsPipeline(shadowRenderPass, pipelines.clearDirtyPagesPipeline);
        SDL_BindGPUVertexStorageBuffers(shadowRenderPass, 0U, &resources.dirtyPageWorkListBuffer, 1U);
        SDL_DrawGPUPrimitivesIndirect(shadowRenderPass, resources.indirectDrawAndCountersBuffer,
                                      virtualShadowClearIndirectDrawByteOffset, 1U);

        SDL_BindGPUGraphicsPipeline(shadowRenderPass, pipelines.renderDirtyPagesPipeline);
        const std::array<SDL_GPUBuffer*, 4U> renderVertexBuffers{{
            inputs.adaptiveTerrainPatchVerticesBuffer,
            resources.dirtyPageWorkListBuffer,
            resources.patchPageDrawPairsBuffer,
            inputs.adaptiveTerrainPatchQuantizationBoundsBuffer,
        }};
        SDL_BindGPUVertexStorageBuffers(shadowRenderPass, 0U, renderVertexBuffers.data(),
                                        static_cast<Uint32>(renderVertexBuffers.size()));
        SDL_PushGPUVertexUniformData(inputs.commandBuffer, 0U, inputs.virtualShadowUniforms,
                                     sizeof(VirtualShadowMapUniforms));
        SDL_PushGPUVertexUniformData(inputs.commandBuffer, 1U, inputs.surfaceUniforms,
                                     sizeof(world::PlanetSurfaceUniforms));
        const SDL_GPUBufferBinding indexBinding{inputs.adaptiveTerrainStaticPatchIndexBuffer, 0U};
        SDL_BindGPUIndexBuffer(shadowRenderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        device::drawGpuIndexedPrimitivesIndirect(shadowRenderPass, resources.indirectDrawAndCountersBuffer,
                                                 virtualShadowTerrainIndirectDrawByteOffset, 1U);
        SDL_EndGPURenderPass(shadowRenderPass);
    }

    return true;
}

[[nodiscard]] inline bool recordVirtualShadowMapGpuPasses(const VirtualShadowPassRecordInputs& inputs) noexcept {
    return recordVirtualShadowMapComputePasses(inputs) && recordVirtualShadowMapRasterPass(inputs);
}

} // namespace derivean::render::virtualShadowMaps::detail
