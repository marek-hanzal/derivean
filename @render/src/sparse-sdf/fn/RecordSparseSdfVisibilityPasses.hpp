#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "sparse-sdf/fn/SparseSdfResourceHelpers.hpp"
#include "sparse-sdf/schema/SparseSdfGridUniforms.hpp"
#include "visibility-buffer/schema/VisibilityBufferResources.hpp"
#include "visibility-buffer/schema/VisibilityFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>

namespace derivean::render::sparseSdf::detail {

[[nodiscard]] inline bool recordSparseSdfVisibilityPasses(
    SDL_GPUCommandBuffer* commandBuffer, const SparseSdfGpuResourceBundle& resources,
    SDL_GPUSampler* linearClampSampler, const visibilityBuffer::VisibilityBufferResources& visibilityResources,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const SparseSdfGridUniforms& activeGridUniforms) noexcept {
    if (commandBuffer == nullptr || resources.raymarchVisibilityPipeline == nullptr ||
        resources.resolveVisibilityPipeline == nullptr || visibilityResources.visibilityPayloadTexture == nullptr ||
        visibilityResources.visibilityDepthBuffer == nullptr || visibilityResources.resolvedSurfaceBuffer == nullptr) {
        return true;
    }
    const std::uint32_t groupCountX = (cameraFrameUniforms.viewportExtentAndReserved.x + 7U) / 8U;
    const std::uint32_t groupCountY = (cameraFrameUniforms.viewportExtentAndReserved.y + 7U) / 8U;

    // Pass 1: Decoupled low-register sphere-tracer writing Channel 6 payload + depth (cycle=false preserves Band B/C).
    const SDL_GPUStorageTextureReadWriteBinding payloadBinding{
        .texture = visibilityResources.visibilityPayloadTexture,
        .mip_level = 0U,
        .layer = 0U,
        .cycle = false,
    };
    const SDL_GPUStorageBufferReadWriteBinding depthBinding{
        .buffer = visibilityResources.visibilityDepthBuffer,
        .cycle = false,
    };
    SDL_GPUComputePass* raymarchPass = SDL_BeginGPUComputePass(commandBuffer, &payloadBinding, 1U, &depthBinding, 1U);
    if (raymarchPass == nullptr) {
        return false;
    }
    const SDL_GPUTextureSamplerBinding atlasSamplerBinding{resources.brickAtlasTexture, linearClampSampler};
    const std::array<SDL_GPUBuffer*, 2U> raymarchReadOnlyBuffers{resources.columnContextClipmapBuffer,
                                                                 resources.stackRecipesBuffer};
    const std::array<SDL_GPUBuffer*, 3U> resolveReadOnlyBuffers{
        resources.columnContextClipmapBuffer, resources.stackRecipesBuffer, resources.stratigraphyRecordsBuffer};
    SDL_BindGPUComputePipeline(raymarchPass, resources.raymarchVisibilityPipeline);
    SDL_BindGPUComputeSamplers(raymarchPass, 0U, &atlasSamplerBinding, 1U);
    SDL_BindGPUComputeStorageTextures(raymarchPass, 0U, &resources.indirectionClipmapTexture, 1U);
    SDL_BindGPUComputeStorageBuffers(raymarchPass, 0U, raymarchReadOnlyBuffers.data(), 2U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &activeGridUniforms, sizeof(activeGridUniforms));
    SDL_DispatchGPUCompute(raymarchPass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(raymarchPass);

    // Pass 2: Channel 6 VolumeStack normal/curvature/optics resolve (cycle=true cycles resolvedSurfaceBuffer fresh).
    const SDL_GPUStorageBufferReadWriteBinding resolvedSurfaceBinding{
        .buffer = visibilityResources.resolvedSurfaceBuffer,
        .cycle = true,
    };
    SDL_GPUComputePass* resolvePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resolvedSurfaceBinding, 1U);
    if (resolvePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(resolvePass, resources.resolveVisibilityPipeline);
    SDL_BindGPUComputeStorageTextures(resolvePass, 0U, &visibilityResources.visibilityPayloadTexture, 1U);
    SDL_BindGPUComputeStorageBuffers(resolvePass, 0U, resolveReadOnlyBuffers.data(), 3U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cameraFrameUniforms, sizeof(cameraFrameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &activeGridUniforms, sizeof(activeGridUniforms));
    SDL_DispatchGPUCompute(resolvePass, groupCountX, groupCountY, 1U);
    SDL_EndGPUComputePass(resolvePass);
    return true;
}

} // namespace derivean::render::sparseSdf::detail
