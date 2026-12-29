#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/AcquireArchetypeFluidPipelines.hpp"
#include "archetype-fluid/fn/ArchetypeFluidDrawDispatch.hpp"
#include "archetype-fluid/fn/ArchetypeFluidResourceHelpers.hpp"
#include "archetype-fluid/schema/TileFluidGpuArenaState.hpp"
#include "archetype-fluid/service/ArchetypeFluidVertexWaveTextures.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "terrain-tile-manager/schema/TerrainTileDrawBatches.hpp"
#include "terrain-tile-manager/schema/TerrainTileGpuArenaState.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <cstdint>

namespace derivean::render::terrainTileManager::detail {

struct TerrainTileOpaqueSceneCopyState {
    SDL_GPUTexture* colorCopyTexture = nullptr;
    SDL_GPUTexture* depthCopyTexture = nullptr;
    SDL_GPUTextureFormat colorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;

    void release(SDL_GPUDevice* device) noexcept {
        archetypeFluid::releaseFluidTextureIfValid(device, colorCopyTexture);
        archetypeFluid::releaseFluidTextureIfValid(device, depthCopyTexture);
        colorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
        widthPixels = heightPixels = 0U;
    }
};

[[nodiscard]] inline bool recordTerrainTileTranslucentFluidPass(
    const device::GraphicsDevice* graphicsDevice, SDL_GPUDevice* device, SDL_GPUTextureFormat swapchainFormat,
    SDL_GPUGraphicsPipeline* translucentFluidHdrPipeline, SDL_GPUGraphicsPipeline* translucentFluidSdrPipeline,
    SDL_GPUGraphicsPipeline* downsampleHdrPipeline, const TerrainTileGpuArenaState& gpuArenas,
    const TerrainTileDrawBatches& drawBatches, const archetypeFluid::ArchetypeFluidVertexWaveTextures& vertexWaveTextures,
    const archetypeFluid::detail::FluidFallbackSamplersAndTextures& fallbacks,
    TerrainTileOpaqueSceneCopyState& sceneCopyStateInOut, SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUTexture* colorTarget, SDL_GPUTextureFormat colorTargetFormat, SDL_GPUTexture* depthTarget,
    std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels,
    const world::SurfaceLightingClipmap& surfaceClipmap,
    const world::VolumetricCloudNoiseTextures& volumetricCloudNoise,
    const world::OceanWaveFieldTextures& oceanWaveFieldTextures,
    const world::AtmosphereLookupTextures& atmosphereLookupTextures,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, const SDL_Rect* viewport) noexcept {
    if (graphicsDevice == nullptr || device == nullptr || commandBuffer == nullptr || colorTarget == nullptr ||
        depthTarget == nullptr || fallbacks.linearClampSampler == nullptr || fallbacks.nearestClampSampler == nullptr) {
        return false;
    }
    const SDL_GPUTextureFormat resolvedColorFormat =
        colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? colorTargetFormat
            : (useLinearHdrPipeline ? archetypeFluid::archetypeFluidHdrColorFormat : swapchainFormat);
    SDL_GPUGraphicsPipeline* pipeline =
        (useLinearHdrPipeline && resolvedColorFormat == archetypeFluid::archetypeFluidHdrColorFormat)
            ? translucentFluidHdrPipeline
            : ((!useLinearHdrPipeline && resolvedColorFormat == swapchainFormat)
                   ? translucentFluidSdrPipeline
                   : archetypeFluid::acquireTranslucentFluidPipeline(*graphicsDevice, resolvedColorFormat));
    if (pipeline == nullptr) {
        return false;
    }
    const std::uint32_t halfWidthPixels = std::max(1U, (depthWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (depthHeightPixels + 1U) / 2U);
    SDL_GPUGraphicsPipeline* downsamplePipeline =
        resolvedColorFormat == archetypeFluid::archetypeFluidHdrColorFormat
            ? downsampleHdrPipeline
            : archetypeFluid::acquireOpaqueSceneDownsamplePipeline(*graphicsDevice, resolvedColorFormat);
    const bool copyOpaqueScene =
        useLinearHdrPipeline && depthWidthPixels > 0U && depthHeightPixels > 0U && downsamplePipeline != nullptr &&
        archetypeFluid::detail::ensureOpaqueSceneCopyTexturePair(
            device, halfWidthPixels, halfHeightPixels, resolvedColorFormat, sceneCopyStateInOut.colorCopyTexture,
            sceneCopyStateInOut.depthCopyTexture, sceneCopyStateInOut.colorFormat, sceneCopyStateInOut.widthPixels,
            sceneCopyStateInOut.heightPixels);
    if (copyOpaqueScene &&
        !archetypeFluid::downsampleOpaqueSceneForTranslucentFluid(
            commandBuffer, downsamplePipeline, colorTarget, sceneCopyStateInOut.colorCopyTexture, depthTarget,
            sceneCopyStateInOut.depthCopyTexture, fallbacks.linearClampSampler, fallbacks.nearestClampSampler)) {
        return false;
    }
    archetypeFluid::TileFluidGpuArenaState translucentFluidView{};
    translucentFluidView.vertexStorageBuffer = gpuArenas.translucentFluidArena.vertexStorageBuffer;
    return archetypeFluid::detail::recordTranslucentFluidDrawPass(
        commandBuffer, colorTarget, depthTarget, pipeline, translucentFluidView,
        gpuArenas.staticFluidIndexState.indexBuffer, vertexWaveTextures, drawBatches.translucentFluidBatches, fallbacks,
        sceneCopyStateInOut.colorCopyTexture, sceneCopyStateInOut.depthCopyTexture, copyOpaqueScene, depthWidthPixels,
        depthHeightPixels, surfaceClipmap, volumetricCloudNoise, oceanWaveFieldTextures, atmosphereLookupTextures,
        surfaceUniforms, explorerView, nearPlaneMeters, farPlaneMeters, useLinearHdrPipeline, viewport);
}

} // namespace derivean::render::terrainTileManager::detail
