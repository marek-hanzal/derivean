#pragma once

#include "gpu-surfels/constant/GpuSurfelConstants.hpp"
#include "gpu-surfels/fn/AcquireGpuSurfelPipelines.hpp"
#include "gpu-surfels/fn/GpuSurfelBufferResources.hpp"
#include "gpu-surfels/schema/GpuSurfelFrameUniforms.hpp"
#include "gpu-surfels/schema/GpuSurfelResetUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cstdint>

namespace derivean::render::gpuSurfels {

[[nodiscard]] inline bool recordGpuSurfelResetPass(SDL_GPUCommandBuffer* commandBuffer,
                                                   SDL_GPUComputePipeline* resetStatePipeline,
                                                   const GpuSurfelBufferResources& resources,
                                                   SDL_GPUBuffer* visibilitySurfelWinnerBuffer, std::uint32_t tileCount,
                                                   std::uint32_t pixelCount) noexcept {
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
        {.buffer = resources.indirectAndCountersBuffer, .cycle = false},
        {.buffer = resources.tileSurfelCountsBuffer, .cycle = false},
        {.buffer = visibilitySurfelWinnerBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* computePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 3U);
    if (computePass == nullptr) {
        return false;
    }
    const GpuSurfelResetUniforms resetUniforms{.resetCounts = {tileCount, pixelCount, 0U, 0U}};
    const std::uint32_t maximumElements = std::max({16U, tileCount, pixelCount});
    SDL_BindGPUComputePipeline(computePass, resetStatePipeline);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &resetUniforms, sizeof(resetUniforms));
    SDL_DispatchGPUCompute(computePass, (maximumElements + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(computePass);
    return true;
}

[[nodiscard]] inline bool recordGpuSurfelBrickCullAndBinPasses(
    SDL_GPUCommandBuffer* commandBuffer, const GpuSurfelPipelineSet& pipelines,
    const GpuSurfelBufferResources& resources, SDL_GPUSampler* nearestClampSampler, SDL_GPUTexture* hiZPyramidTexture,
    SDL_GPUTexture* indirectionClipmapTexture, const GpuSurfelFrameUniforms& frameUniforms,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrame,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const terrain::sparseSdf::SparseSdfGridUniforms& gridUniforms) noexcept {
    const SDL_GPUTextureSamplerBinding hiZBinding{
        hiZPyramidTexture != nullptr ? hiZPyramidTexture : resources.fallbackHiZTexture, nearestClampSampler};

    // Pass 1: Level-0 brick frustum + distance + Hi-Z cull.
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> brickCullWriteBindings{{
        {.buffer = resources.visibleBrickIndicesBuffer, .cycle = false},
        {.buffer = resources.indirectAndCountersBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* brickCullPass =
        SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, brickCullWriteBindings.data(), 2U);
    if (brickCullPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUBuffer*, 2U> brickCullReadBuffers{resources.brickMetadataBuffer,
                                                              resources.brickScatterSummaryBuffer};
    SDL_BindGPUComputePipeline(brickCullPass, pipelines.cullBricksPipeline);
    SDL_BindGPUComputeSamplers(brickCullPass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageBuffers(brickCullPass, 0U, brickCullReadBuffers.data(), 2U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_DispatchGPUCompute(brickCullPass, (frameUniforms.countsAndHiZMipCount.x + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(brickCullPass);

    // Pass 2: Indirect per-surfel culling, prefix-hash distance thinning, and small vs 16x16 tile binning.
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 5U> binWriteBindings{{
        {.buffer = resources.smallVisibleSurfelIndicesBuffer, .cycle = false},
        {.buffer = resources.tileSurfelCountsBuffer, .cycle = false},
        {.buffer = resources.tileSurfelListsBuffer, .cycle = false},
        {.buffer = resources.indirectAndCountersBuffer, .cycle = false},
        {.buffer = resources.nonEmptyTileIndicesBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* binPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, binWriteBindings.data(), 5U);
    if (binPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUBuffer*, 3U> binReadBuffers{resources.visibleBrickIndicesBuffer,
                                                        resources.brickMetadataBuffer, resources.surfelPoolBuffer};
    SDL_BindGPUComputePipeline(binPass, pipelines.cullAndBinSurfelsPipeline);
    SDL_BindGPUComputeSamplers(binPass, 0U, &hiZBinding, 1U);
    SDL_BindGPUComputeStorageTextures(binPass, 0U, &indirectionClipmapTexture, 1U);
    SDL_BindGPUComputeStorageBuffers(binPass, 0U, binReadBuffers.data(), 3U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrame, sizeof(cameraFrame));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 3U, &gridUniforms, sizeof(gridUniforms));
    SDL_DispatchGPUComputeIndirect(binPass, resources.indirectAndCountersBuffer, 0U);
    SDL_EndGPUComputePass(binPass);
    return true;
}

[[nodiscard]] inline bool recordGpuSurfelRasterAndResolvePasses(
    SDL_GPUCommandBuffer* commandBuffer, const GpuSurfelPipelineSet& pipelines,
    const GpuSurfelBufferResources& resources, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
    const GpuSurfelFrameUniforms& frameUniforms, const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrame,
    const world::PlanetSurfaceUniforms& surfaceUniforms) noexcept {
    constexpr std::uint32_t smallSurfelIndirectByteOffset = 16U;
    constexpr std::uint32_t nonEmptyTileIndirectByteOffset = 48U;

    // Path A Subpass 1: 32-bit atomic InterlockedMax depth rasterization for <= 4x4 px surfels.
    const SDL_GPUStorageBufferReadWriteBinding depthWriteBinding{.buffer = visibilityResources.visibilityDepthBuffer,
                                                                 .cycle = false};
    SDL_GPUComputePass* smallDepthPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &depthWriteBinding, 1U);
    if (smallDepthPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUBuffer*, 4U> smallDepthReadBuffers{
        resources.smallVisibleSurfelIndicesBuffer, resources.surfelPoolBuffer, resources.indirectAndCountersBuffer,
        resources.brickSlotOriginBuffer};
    SDL_BindGPUComputePipeline(smallDepthPass, pipelines.rasterizeSmallDepthPipeline);
    SDL_BindGPUComputeStorageBuffers(smallDepthPass, 0U, smallDepthReadBuffers.data(), 4U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrame, sizeof(cameraFrame));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_DispatchGPUComputeIndirect(smallDepthPass, resources.indirectAndCountersBuffer, smallSurfelIndirectByteOffset);
    SDL_EndGPUComputePass(smallDepthPass);

    // Path A Subpass 2 (mandatory barrier above): deterministic winner ID selection matching winning depth.
    const SDL_GPUStorageBufferReadWriteBinding winnerWriteBinding{
        .buffer = visibilityResources.visibilitySurfelWinnerBuffer, .cycle = false};
    SDL_GPUComputePass* smallWinnerPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &winnerWriteBinding, 1U);
    if (smallWinnerPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUBuffer*, 5U> smallWinnerReadBuffers{
        resources.smallVisibleSurfelIndicesBuffer, resources.surfelPoolBuffer, resources.indirectAndCountersBuffer,
        visibilityResources.visibilityDepthBuffer, resources.brickSlotOriginBuffer};
    SDL_BindGPUComputePipeline(smallWinnerPass, pipelines.rasterizeSmallWinnerPipeline);
    SDL_BindGPUComputeStorageBuffers(smallWinnerPass, 0U, smallWinnerReadBuffers.data(), 5U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrame, sizeof(cameraFrame));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_DispatchGPUComputeIndirect(smallWinnerPass, resources.indirectAndCountersBuffer, smallSurfelIndirectByteOffset);
    SDL_EndGPUComputePass(smallWinnerPass);

    // Path B: Indirect-dispatched 16x16 screen-tile groupshared rasterizer for ONLY non-empty large-surfel tiles.
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> largeTileWriteBindings{{
        {.buffer = visibilityResources.visibilityDepthBuffer, .cycle = false},
        {.buffer = visibilityResources.visibilitySurfelWinnerBuffer, .cycle = false},
    }};
    SDL_GPUComputePass* largeTilePass =
        SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, largeTileWriteBindings.data(), 2U);
    if (largeTilePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUBuffer*, 5U> largeTileReadBuffers{
        resources.tileSurfelCountsBuffer, resources.tileSurfelListsBuffer, resources.surfelPoolBuffer,
        resources.brickSlotOriginBuffer, resources.nonEmptyTileIndicesBuffer};
    SDL_BindGPUComputePipeline(largeTilePass, pipelines.rasterizeLargeTilesPipeline);
    SDL_BindGPUComputeStorageBuffers(largeTilePass, 0U, largeTileReadBuffers.data(), 5U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrame, sizeof(cameraFrame));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_DispatchGPUComputeIndirect(largeTilePass, resources.indirectAndCountersBuffer, nonEmptyTileIndirectByteOffset);
    SDL_EndGPUComputePass(largeTilePass);

    // Path C: Channel 7 Unified Visibility Resolve with smooth sub-pixel Band A SDF fade & Toksvig specular AA.
    const SDL_GPUStorageTextureReadWriteBinding payloadWriteBinding{
        .texture = visibilityResources.visibilityPayloadTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
    };
    const SDL_GPUStorageBufferReadWriteBinding resolvedWriteBinding{.buffer = visibilityResources.resolvedSurfaceBuffer,
                                                                    .cycle = false};
    SDL_GPUComputePass* resolvePass =
        SDL_BeginGPUComputePass(commandBuffer, &payloadWriteBinding, 1U, &resolvedWriteBinding, 1U);
    if (resolvePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUBuffer*, 4U> resolveReadBuffers{
        visibilityResources.visibilitySurfelWinnerBuffer, visibilityResources.visibilityDepthBuffer,
        resources.surfelPoolBuffer, resources.brickSlotOriginBuffer};
    SDL_BindGPUComputePipeline(resolvePass, pipelines.resolveVisibilityPipeline);
    SDL_BindGPUComputeStorageBuffers(resolvePass, 0U, resolveReadBuffers.data(), 4U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &cameraFrame, sizeof(cameraFrame));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &surfaceUniforms, sizeof(surfaceUniforms));
    const std::uint32_t resolveGroupsX =
        (cameraFrame.viewportExtentAndReserved.x + visibilityBuffer::visibilityComputeThreadGroupSize - 1U) /
        visibilityBuffer::visibilityComputeThreadGroupSize;
    const std::uint32_t resolveGroupsY =
        (cameraFrame.viewportExtentAndReserved.y + visibilityBuffer::visibilityComputeThreadGroupSize - 1U) /
        visibilityBuffer::visibilityComputeThreadGroupSize;
    SDL_DispatchGPUCompute(resolvePass, resolveGroupsX, resolveGroupsY, 1U);
    SDL_EndGPUComputePass(resolvePass);
    return true;
}

} // namespace derivean::render::gpuSurfels
