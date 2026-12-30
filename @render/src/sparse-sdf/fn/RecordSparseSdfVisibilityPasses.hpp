#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/SparseSdfResourceHelpers.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>

namespace derivean::render::sparseSdf::detail {

[[nodiscard]] inline bool recordSparseSdfVisibilityPasses(
    SDL_GPUDevice* device, SDL_GPUCommandBuffer* commandBuffer, SparseSdfGpuResourceBundle& resources,
    SDL_GPUSampler* linearClampSampler, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const SparseSdfGridUniforms& activeGridUniforms) noexcept {
    if (device == nullptr || commandBuffer == nullptr || resources.pretraceConePipeline == nullptr ||
        resources.raymarchVisibilityPipeline == nullptr || resources.refineColumnarSharpPipeline == nullptr ||
        resources.refineFacetedSharpPipeline == nullptr || resources.resolveVisibilityPipeline == nullptr ||
        visibilityResources.visibilityPayloadTexture == nullptr ||
        visibilityResources.visibilityDepthBuffer == nullptr || visibilityResources.resolvedSurfaceBuffer == nullptr) {
        return true;
    }
    const std::uint32_t viewportWidth = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeight = cameraFrameUniforms.viewportExtentAndReserved.y;
    if (!ensureSparseSdfConePretraceTexture(device, resources, viewportWidth, viewportHeight) ||
        !ensureSparseSdfSharpTileRecordsBuffer(device, resources, viewportWidth, viewportHeight)) {
        return false;
    }

    SparseSdfGridUniforms passGridUniforms = activeGridUniforms;
    passGridUniforms.clipmapDimensionsAndCounts.z = resources.sharpTileCapacityPerKind;

    const std::uint32_t pretraceGroupCountX = (resources.conePretraceWidth + 7U) / 8U;
    const std::uint32_t pretraceGroupCountY = (resources.conePretraceHeight + 7U) / 8U;
    const std::uint32_t groupCountX = (viewportWidth + 7U) / 8U;
    const std::uint32_t groupCountY = (viewportHeight + 7U) / 8U;
    const std::uint32_t gridFlags = passGridUniforms.clipmapDimensionsAndCounts.w;
    const bool columnarSharpEnabled = (gridFlags & sparseSdfGridFlagHasColumnarRecipes) != 0U;
    const bool facetedSharpEnabled = (gridFlags & sparseSdfGridFlagHasFacetedRecipes) != 0U;
    const bool anySharpEnabled = columnarSharpEnabled || facetedSharpEnabled;

    if (anySharpEnabled) {
        SDL_GPUCopyPass* resetPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (resetPass == nullptr) {
            return false;
        }
        const SDL_GPUTransferBufferLocation sourceLocation{resources.sharpTileIndirectResetTransferBuffer, 0U};
        const SDL_GPUBufferRegion destinationRegion{resources.sharpTileIndirectDispatchBuffer, 0U,
                                                    sparseSdfSharpTileIndirectDispatchBytes};
        SDL_UploadToGPUBuffer(resetPass, &sourceLocation, &destinationRegion, true);
        SDL_EndGPUCopyPass(resetPass);
    }

    const SDL_GPUTextureSamplerBinding atlasSamplerBinding{resources.brickAtlasTexture, linearClampSampler};

    // Pass 1a: 1/4-res conservative 4x4 cone pre-trace (16x fewer threads) accelerating open-air & sky rays.
    const SDL_GPUStorageTextureReadWriteBinding pretraceTextureBinding{
        .texture = resources.conePretraceStartTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = true,
    };
    SDL_GPUComputePass* pretracePass = SDL_BeginGPUComputePass(commandBuffer, &pretraceTextureBinding, 1U, nullptr, 0U);
    if (pretracePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(pretracePass, resources.pretraceConePipeline);
    SDL_BindGPUComputeSamplers(pretracePass, 0U, &atlasSamplerBinding, 1U);
    SDL_BindGPUComputeStorageTextures(pretracePass, 0U, &resources.indirectionClipmapTexture, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &passGridUniforms, sizeof(passGridUniforms));
    SDL_DispatchGPUCompute(pretracePass, pretraceGroupCountX, pretraceGroupCountY, 1U);
    SDL_EndGPUComputePass(pretracePass);

    // Pass 1b: Pure-texture Band A sphere-tracer writing Channel 6 payload + depth & compacting split sharp tiles.
    const SDL_GPUStorageTextureReadWriteBinding payloadBinding{
        .texture = visibilityResources.visibilityPayloadTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
    };
    const std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> raymarchWriteBuffers{{
        {.buffer = visibilityResources.visibilityDepthBuffer, .cycle = false},
        {.buffer = resources.sharpTileIndirectDispatchBuffer, .cycle = false},
        {.buffer = resources.sharpTileRecordsBuffer, .cycle = anySharpEnabled},
    }};
    SDL_GPUComputePass* raymarchPass =
        SDL_BeginGPUComputePass(commandBuffer, &payloadBinding, 1U, raymarchWriteBuffers.data(), 3U);
    if (raymarchPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTexture*, 2U> raymarchReadOnlyTextures{resources.indirectionClipmapTexture,
                                                                   resources.conePretraceStartTexture};
    const std::array<SDL_GPUBuffer*, 2U> raymarchReadOnlyBuffers{resources.columnContextClipmapBuffer,
                                                                 resources.stackRecipesBuffer};
    SDL_BindGPUComputePipeline(raymarchPass, resources.raymarchVisibilityPipeline);
    SDL_BindGPUComputeSamplers(raymarchPass, 0U, &atlasSamplerBinding, 1U);
    SDL_BindGPUComputeStorageTextures(raymarchPass, 0U, raymarchReadOnlyTextures.data(), 2U);
    SDL_BindGPUComputeStorageBuffers(raymarchPass, 0U, raymarchReadOnlyBuffers.data(), 2U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &passGridUniforms, sizeof(passGridUniforms));
    SDL_DispatchGPUCompute(raymarchPass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(raymarchPass);

    // Pass 1c: Split zero-spill indirect sharp geometry refiners (< 28 m); write precomputed normal/optics into word0.
    if (anySharpEnabled) {
        const std::array<SDL_GPUStorageBufferReadWriteBinding, 2U> sharpWriteBuffers{{
            {.buffer = visibilityResources.visibilityDepthBuffer, .cycle = false},
            {.buffer = visibilityResources.resolvedSurfaceBuffer, .cycle = true},
        }};
        SDL_GPUComputePass* sharpPass =
            SDL_BeginGPUComputePass(commandBuffer, &payloadBinding, 1U, sharpWriteBuffers.data(), 2U);
        if (sharpPass == nullptr) {
            return false;
        }
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &passGridUniforms, sizeof(passGridUniforms));
        if (columnarSharpEnabled) {
            const std::array<SDL_GPUBuffer*, 3U> columnarBuffers{
                resources.columnContextClipmapBuffer, resources.stackRecipesBuffer, resources.sharpTileRecordsBuffer};
            SDL_BindGPUComputePipeline(sharpPass, resources.refineColumnarSharpPipeline);
            SDL_BindGPUComputeStorageBuffers(sharpPass, 0U, columnarBuffers.data(), 3U);
            SDL_DispatchGPUComputeIndirect(sharpPass, resources.sharpTileIndirectDispatchBuffer, 0U);
        }
        if (facetedSharpEnabled) {
            const std::array<SDL_GPUBuffer*, 4U> facetedBuffers{
                resources.columnContextClipmapBuffer, resources.stackRecipesBuffer, resources.stratigraphyRecordsBuffer,
                resources.sharpTileRecordsBuffer};
            SDL_BindGPUComputePipeline(sharpPass, resources.refineFacetedSharpPipeline);
            SDL_BindGPUComputeStorageBuffers(sharpPass, 0U, facetedBuffers.data(), 4U);
            SDL_DispatchGPUComputeIndirect(sharpPass, resources.sharpTileIndirectDispatchBuffer, 16U);
        }
        SDL_EndGPUComputePass(sharpPass);
    }

    // Pass 2: Unified Band A optics resolve for all pixels (reuses Pass 1c normal/optics when word0.w == 1u).
    const SDL_GPUStorageBufferReadWriteBinding resolvedSurfaceBinding{
        .buffer = visibilityResources.resolvedSurfaceBuffer,
        .cycle = !anySharpEnabled,
    };
    SDL_GPUComputePass* resolvePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resolvedSurfaceBinding, 1U);
    if (resolvePass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTexture*, 2U> resolveReadOnlyTextures{visibilityResources.visibilityPayloadTexture,
                                                                  resources.indirectionClipmapTexture};
    const std::array<SDL_GPUBuffer*, 3U> sharedReadOnlyBuffers{
        resources.columnContextClipmapBuffer, resources.stackRecipesBuffer, resources.stratigraphyRecordsBuffer};
    SDL_BindGPUComputePipeline(resolvePass, resources.resolveVisibilityPipeline);
    SDL_BindGPUComputeSamplers(resolvePass, 0U, &atlasSamplerBinding, 1U);
    SDL_BindGPUComputeStorageTextures(resolvePass, 0U, resolveReadOnlyTextures.data(), 2U);
    SDL_BindGPUComputeStorageBuffers(resolvePass, 0U, sharedReadOnlyBuffers.data(), 3U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &passGridUniforms, sizeof(passGridUniforms));
    SDL_DispatchGPUCompute(resolvePass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(resolvePass);
    return true;
}

// Pass 3: Half-res (2x2 block) 3D SDF cone shadow + 2-tap crevice AO with in-group bilateral upsample into
// word1.z[16..31]. Dispatched after Channel 7 3D Surfel visibility resolve so both Channel 6 terrain and Channel 7
// surfels/vegetation tufts receive volumetric 0..36 m cone shadows and crevice occlusion.
[[nodiscard]] inline bool recordSparseSdfConeLightingPass(
    SDL_GPUCommandBuffer* commandBuffer, const SparseSdfGpuResourceBundle& resources,
    SDL_GPUSampler* linearClampSampler, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const SparseSdfGridUniforms& activeGridUniforms) noexcept {
    if (commandBuffer == nullptr || resources.traceConeLightingPipeline == nullptr ||
        visibilityResources.visibilityDepthBuffer == nullptr || visibilityResources.resolvedSurfaceBuffer == nullptr) {
        return true;
    }
    const std::uint32_t viewportWidth = cameraFrameUniforms.viewportExtentAndReserved.x;
    const std::uint32_t viewportHeight = cameraFrameUniforms.viewportExtentAndReserved.y;
    if (viewportWidth == 0U || viewportHeight == 0U) {
        return true;
    }
    const std::uint32_t coneGroupCountX = (((viewportWidth + 1U) >> 1U) + 7U) / 8U;
    const std::uint32_t coneGroupCountY = (((viewportHeight + 1U) >> 1U) + 7U) / 8U;
    const SDL_GPUTextureSamplerBinding atlasSamplerBinding{resources.brickAtlasTexture, linearClampSampler};
    const SDL_GPUStorageBufferReadWriteBinding coneResolvedBinding{
        .buffer = visibilityResources.resolvedSurfaceBuffer,
        .cycle = false,
    };
    SDL_GPUComputePass* conePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &coneResolvedBinding, 1U);
    if (conePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(conePass, resources.traceConeLightingPipeline);
    SDL_BindGPUComputeSamplers(conePass, 0U, &atlasSamplerBinding, 1U);
    SDL_BindGPUComputeStorageTextures(conePass, 0U, &resources.indirectionClipmapTexture, 1U);
    SDL_BindGPUComputeStorageBuffers(conePass, 0U, &visibilityResources.visibilityDepthBuffer, 1U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &activeGridUniforms, sizeof(activeGridUniforms));
    SDL_DispatchGPUCompute(conePass, coneGroupCountX, coneGroupCountY, 1U);
    SDL_EndGPUComputePass(conePass);
    return true;
}

} // namespace derivean::render::sparseSdf::detail
