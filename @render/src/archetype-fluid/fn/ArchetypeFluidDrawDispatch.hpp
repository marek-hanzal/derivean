#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/ArchetypeFluidResourceHelpers.hpp"
#include "archetype-fluid/schema/ArchetypeFluidPassUniforms.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "archetype-fluid/service/ArchetypeFluidVertexWaveTextures.hpp"
#include "cascade-shadows/schema/CascadeShadowShaderUniforms.hpp"
#include "cascade-shadows/service/CascadeShadowRenderer.hpp"
#include "planet-surface/schema/AtmosphereLookupUniforms.hpp"
#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "screen-space-occlusion/service/ScreenSpaceAmbientOcclusion.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <array>
#include <cstdint>
#include <span>

namespace derivean::render::archetypeFluid::detail {

struct FluidFallbackSamplersAndTextures {
    SDL_GPUSampler* linearClampSampler = nullptr;
    SDL_GPUSampler* nearestClampSampler = nullptr;
    SDL_GPUTexture* fallbackColorTexture2d = nullptr;
    SDL_GPUTexture* fallbackDepthTexture2d = nullptr;
    SDL_GPUTexture* fallbackTexture2dArray = nullptr;
    SDL_GPUTexture* fallbackTexture3d = nullptr;
    SDL_GPUGraphicsPipeline* cdlodHdrDepthEqualPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodSdrDepthEqualPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodHdrDepthEqualFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodSdrDepthEqualFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodHdrDepthWriteFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodSdrDepthWriteFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricHdrDepthEqualFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricSdrDepthEqualFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricHdrDepthWriteFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricSdrDepthWriteFastFroxelPipeline = nullptr;
};

[[nodiscard]] inline bool initializeFluidFallbackTexturesOnce(SDL_GPUCommandBuffer* commandBuffer,
                                                              const FluidFallbackSamplersAndTextures& fallbacks,
                                                              bool& initializedInOut,
                                                              bool& pendingInitializationInOut) noexcept {
    if (initializedInOut || pendingInitializationInOut) {
        return true;
    }
    if (!clearSinglePixelFluidFallbackTexture(commandBuffer, fallbacks.fallbackColorTexture2d, 0.0f) ||
        !clearSinglePixelFluidFallbackTexture(commandBuffer, fallbacks.fallbackDepthTexture2d, 0.0f) ||
        !clearSinglePixelFluidFallbackTexture(commandBuffer, fallbacks.fallbackTexture2dArray, 1.0f) ||
        !clearSinglePixelFluidFallbackTexture(commandBuffer, fallbacks.fallbackTexture3d, 0.0f)) {
        return false;
    }
    pendingInitializationInOut = true;
    return true;
}

[[nodiscard]] inline bool ensureOpaqueSceneCopyTexturePair(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                           std::uint32_t heightPixels, SDL_GPUTextureFormat colorFormat,
                                                           SDL_GPUTexture*& colorCopyTextureInOut,
                                                           SDL_GPUTexture*& depthCopyTextureInOut,
                                                           SDL_GPUTextureFormat& copyColorFormatInOut,
                                                           std::uint32_t& copyWidthPixelsInOut,
                                                           std::uint32_t& copyHeightPixelsInOut) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U || colorFormat == SDL_GPU_TEXTUREFORMAT_INVALID) {
        return false;
    }
    if (colorCopyTextureInOut != nullptr && depthCopyTextureInOut != nullptr && copyWidthPixelsInOut == widthPixels &&
        copyHeightPixelsInOut == heightPixels && copyColorFormatInOut == colorFormat) {
        return true;
    }
    releaseFluidTextureIfValid(device, colorCopyTextureInOut);
    releaseFluidTextureIfValid(device, depthCopyTextureInOut);
    copyColorFormatInOut = SDL_GPU_TEXTUREFORMAT_INVALID;
    copyWidthPixelsInOut = copyHeightPixelsInOut = 0U;
    constexpr SDL_GPUTextureUsageFlags copyUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    colorCopyTextureInOut = createFluidTexture2d(device, widthPixels, heightPixels, colorFormat, copyUsage);
    depthCopyTextureInOut =
        createFluidTexture2d(device, widthPixels, heightPixels, archetypeFluidDepthCopyFormat, copyUsage);
    if (colorCopyTextureInOut == nullptr || depthCopyTextureInOut == nullptr) {
        releaseFluidTextureIfValid(device, colorCopyTextureInOut);
        releaseFluidTextureIfValid(device, depthCopyTextureInOut);
        return false;
    }
    copyColorFormatInOut = colorFormat;
    copyWidthPixelsInOut = widthPixels;
    copyHeightPixelsInOut = heightPixels;
    return true;
}

inline void recordOpaqueFluidDrawPass(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                      SDL_GPUGraphicsPipeline* pipeline, const TileFluidGpuArenaState& opaqueArena,
                                      SDL_GPUBuffer* staticStitchedIndexBuffer,
                                      std::span<const TileFluidDrawBatch> drawBatches,
                                      const FluidFallbackSamplersAndTextures& fallbacks,
                                      const world::PlanetSurfaceUniforms& surfaceUniforms,
                                      const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
                                      const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
                                      const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
                                      const world::SurfaceLightingClipmap* surfaceClipmap,
                                      const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
                                      const world::AtmosphereLookupTextures* atmosphereLookupTextures,
                                      const world::CascadeShadowRenderer* cascadeShadowRenderer,
                                      const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion) noexcept {
    if (renderPass == nullptr || commandBuffer == nullptr || pipeline == nullptr || drawBatches.empty() ||
        opaqueArena.vertexStorageBuffer == nullptr || staticStitchedIndexBuffer == nullptr) {
        return;
    }

    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    if (surfaceClipmap != nullptr) {
        surfaceClipmap->bind(renderPass);
    } else {
        const std::array<SDL_GPUTextureSamplerBinding, 3U> fallbackClipmap{{
            {fallbacks.fallbackTexture2dArray, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture2dArray, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture2dArray, fallbacks.linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 0U, fallbackClipmap.data(), 3U);
    }
    if (volumetricCloudNoise != nullptr) {
        volumetricCloudNoise->bind(renderPass, 3U);
    } else {
        const std::array<SDL_GPUTextureSamplerBinding, 2U> fallbackClouds{{
            {fallbacks.fallbackTexture3d, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture3d, fallbacks.linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 3U, fallbackClouds.data(), 2U);
    }
    if (atmosphereLookupTextures != nullptr) {
        atmosphereLookupTextures->bind(renderPass, 5U);
    } else {
        const std::array<SDL_GPUTextureSamplerBinding, 3U> fallbackAtmosphere{{
            {fallbacks.fallbackTexture3d, fallbacks.linearClampSampler},
            {fallbacks.fallbackTexture3d, fallbacks.linearClampSampler},
            {fallbacks.fallbackColorTexture2d, fallbacks.linearClampSampler},
        }};
        SDL_BindGPUFragmentSamplers(renderPass, 5U, fallbackAtmosphere.data(), 3U);
    }
    if (cascadeShadowRenderer != nullptr) {
        cascadeShadowRenderer->bindShadowMap(renderPass, 8U);
    } else {
        const SDL_GPUTextureSamplerBinding fallbackShadow{fallbacks.fallbackTexture2dArray,
                                                          fallbacks.nearestClampSampler};
        SDL_BindGPUFragmentSamplers(renderPass, 8U, &fallbackShadow, 1U);
    }
    if (screenSpaceOcclusion != nullptr) {
        screenSpaceOcclusion->bind(renderPass, 9U);
    } else {
        const SDL_GPUTextureSamplerBinding fallbackOcclusion{fallbacks.fallbackColorTexture2d,
                                                             fallbacks.linearClampSampler};
        SDL_BindGPUFragmentSamplers(renderPass, 9U, &fallbackOcclusion, 1U);
    }

    const world::AtmosphereLookupSamplingUniforms resolvedLookup =
        atmosphereLookupUniforms != nullptr ? *atmosphereLookupUniforms : world::AtmosphereLookupSamplingUniforms{};
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &resolvedLookup, sizeof(resolvedLookup));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &magmaCrustUniforms, sizeof(magmaCrustUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 3U, &cascadeShadowUniforms, sizeof(cascadeShadowUniforms));

    SDL_GPUBuffer* vertexStorageBuffer = opaqueArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{staticStitchedIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);

    for (const TileFluidDrawBatch& batch : drawBatches) {
        const ArchetypeFluidBatchUniforms batchUniforms{batch.firstVertex, 0U, 0U, 0U};
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }
}

[[nodiscard]] inline bool recordTranslucentFluidDrawPass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget, SDL_GPUTexture* depthTarget,
    SDL_GPUGraphicsPipeline* pipeline, const TileFluidGpuArenaState& translucentArena,
    SDL_GPUBuffer* staticStitchedIndexBuffer, const ArchetypeFluidVertexWaveTextures& vertexWaveTextures,
    std::span<const TileFluidDrawBatch> drawBatches, const FluidFallbackSamplersAndTextures& fallbacks,
    SDL_GPUTexture* opaqueSceneCopyTexture, SDL_GPUTexture* opaqueDepthCopyTexture, bool hasOpaqueSceneCopies,
    std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels,
    const world::SurfaceLightingClipmap& surfaceClipmap,
    const world::VolumetricCloudNoiseTextures& volumetricCloudNoise,
    const world::OceanWaveFieldTextures& oceanWaveFieldTextures,
    const world::AtmosphereLookupTextures& atmosphereLookupTextures,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, const SDL_Rect* viewport) noexcept {
    const bool storeDepthAfterPass = surfaceUniforms.regionalGeometry.z != 0U;
    const SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = colorTarget, .load_op = SDL_GPU_LOADOP_LOAD, .store_op = SDL_GPU_STOREOP_STORE};
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = depthTarget,
        .load_op = SDL_GPU_LOADOP_LOAD,
        .store_op = storeDepthAfterPass ? SDL_GPU_STOREOP_STORE : SDL_GPU_STOREOP_DONT_CARE};
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return false;
    }
    applyFluidPassViewport(renderPass, viewport);
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);

    static_cast<void>(vertexWaveTextures);
    oceanWaveFieldTextures.bindVertex(renderPass, 0U);
    surfaceClipmap.bind(renderPass);
    volumetricCloudNoise.bind(renderPass, 3U);
    oceanWaveFieldTextures.bind(renderPass, 5U);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> opaqueSceneBindings{{
        {hasOpaqueSceneCopies ? opaqueSceneCopyTexture : fallbacks.fallbackColorTexture2d,
         fallbacks.linearClampSampler},
        {hasOpaqueSceneCopies ? opaqueDepthCopyTexture : fallbacks.fallbackDepthTexture2d,
         fallbacks.nearestClampSampler},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, 7U, opaqueSceneBindings.data(), 2U);
    atmosphereLookupTextures.bind(renderPass, 9U);

    const world::AtmosphereLookupSamplingUniforms lookupUniforms = atmosphereLookupTextures.samplingUniforms();
    const ArchetypeTranslucentFluidPassUniforms basePassUniforms = buildTranslucentFluidPassUniforms(
        hasOpaqueSceneCopies ? depthWidthPixels : 0U, hasOpaqueSceneCopies ? depthHeightPixels : 0U, explorerView,
        nearPlaneMeters, farPlaneMeters, useLinearHdrPipeline, hasOpaqueSceneCopies, viewport);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &surfaceUniforms, sizeof(surfaceUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &basePassUniforms, sizeof(basePassUniforms));
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &lookupUniforms, sizeof(lookupUniforms));

    SDL_GPUBuffer* vertexStorageBuffer = translucentArena.vertexStorageBuffer;
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &vertexStorageBuffer, 1U);
    const SDL_GPUBufferBinding indexBinding{staticStitchedIndexBuffer, 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);

    for (const TileFluidDrawBatch& batch : drawBatches) {
        ArchetypeTranslucentFluidPassUniforms batchUniforms = basePassUniforms;
        batchUniforms.viewportSizeAndOffsets.x = batch.firstVertex;
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &batchUniforms, sizeof(batchUniforms));
        SDL_DrawGPUIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
    }

    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::render::archetypeFluid::detail
