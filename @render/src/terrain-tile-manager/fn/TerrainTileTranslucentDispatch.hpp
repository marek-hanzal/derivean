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

namespace derivean::render::terrainTileManager {

struct TerrainTileTranslucentPassInputs {
    SDL_GPUCommandBuffer* commandBuffer = nullptr;
    SDL_GPUTexture* colorTarget = nullptr;
    SDL_GPUTextureFormat colorTargetFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    SDL_GPUTexture* depthTarget = nullptr;
    std::uint32_t depthWidthPixels = 0U;
    std::uint32_t depthHeightPixels = 0U;
    const world::SurfaceLightingClipmap* surfaceClipmap = nullptr;
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise = nullptr;
    const world::OceanWaveFieldTextures* oceanWaveFieldTextures = nullptr;
    const world::AtmosphereLookupTextures* atmosphereLookupTextures = nullptr;
    const world::PlanetSurfaceUniforms* surfaceUniforms = nullptr;
    const engine::surfaceExplorer::SurfaceExplorerView* explorerView = nullptr;
    float nearPlaneMeters = 0.06f;
    float farPlaneMeters = 1.0e6f;
    bool useLinearHdrPipeline = false;
    const SDL_Rect* viewport = nullptr;
};

namespace detail {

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
    const TerrainTileDrawBatches& drawBatches,
    const archetypeFluid::ArchetypeFluidVertexWaveTextures& vertexWaveTextures,
    const archetypeFluid::detail::FluidFallbackSamplersAndTextures& fallbacks,
    TerrainTileOpaqueSceneCopyState& sceneCopyStateInOut, const TerrainTileTranslucentPassInputs& passInputs) noexcept {
    if (graphicsDevice == nullptr || device == nullptr || passInputs.commandBuffer == nullptr ||
        passInputs.colorTarget == nullptr || passInputs.depthTarget == nullptr ||
        passInputs.surfaceClipmap == nullptr || passInputs.volumetricCloudNoise == nullptr ||
        passInputs.oceanWaveFieldTextures == nullptr || passInputs.atmosphereLookupTextures == nullptr ||
        passInputs.surfaceUniforms == nullptr || passInputs.explorerView == nullptr ||
        fallbacks.linearClampSampler == nullptr || fallbacks.nearestClampSampler == nullptr) {
        return false;
    }
    const SDL_GPUTextureFormat resolvedColorFormat =
        passInputs.colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? passInputs.colorTargetFormat
            : (passInputs.useLinearHdrPipeline ? archetypeFluid::archetypeFluidHdrColorFormat : swapchainFormat);
    SDL_GPUGraphicsPipeline* pipeline =
        (passInputs.useLinearHdrPipeline && resolvedColorFormat == archetypeFluid::archetypeFluidHdrColorFormat)
            ? translucentFluidHdrPipeline
            : ((!passInputs.useLinearHdrPipeline && resolvedColorFormat == swapchainFormat)
                   ? translucentFluidSdrPipeline
                   : archetypeFluid::acquireTranslucentFluidPipeline(*graphicsDevice, resolvedColorFormat));
    if (pipeline == nullptr) {
        return false;
    }
    const std::uint32_t halfWidthPixels = std::max(1U, (passInputs.depthWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (passInputs.depthHeightPixels + 1U) / 2U);
    SDL_GPUGraphicsPipeline* downsamplePipeline =
        resolvedColorFormat == archetypeFluid::archetypeFluidHdrColorFormat
            ? downsampleHdrPipeline
            : archetypeFluid::acquireOpaqueSceneDownsamplePipeline(*graphicsDevice, resolvedColorFormat);
    const bool copyOpaqueScene =
        passInputs.useLinearHdrPipeline && passInputs.depthWidthPixels > 0U && passInputs.depthHeightPixels > 0U &&
        downsamplePipeline != nullptr &&
        archetypeFluid::detail::ensureOpaqueSceneCopyTexturePair(
            device, halfWidthPixels, halfHeightPixels, resolvedColorFormat, sceneCopyStateInOut.colorCopyTexture,
            sceneCopyStateInOut.depthCopyTexture, sceneCopyStateInOut.colorFormat, sceneCopyStateInOut.widthPixels,
            sceneCopyStateInOut.heightPixels);
    if (copyOpaqueScene &&
        !archetypeFluid::downsampleOpaqueSceneForTranslucentFluid(
            passInputs.commandBuffer, downsamplePipeline, passInputs.colorTarget, sceneCopyStateInOut.colorCopyTexture,
            passInputs.depthTarget, sceneCopyStateInOut.depthCopyTexture, fallbacks.linearClampSampler,
            fallbacks.nearestClampSampler)) {
        return false;
    }
    archetypeFluid::TileFluidGpuArenaState translucentFluidView{};
    translucentFluidView.vertexStorageBuffer = gpuArenas.translucentFluidArena.vertexStorageBuffer;
    return archetypeFluid::detail::recordTranslucentFluidDrawPass(
        passInputs.commandBuffer, passInputs.colorTarget, passInputs.depthTarget, pipeline, translucentFluidView,
        gpuArenas.staticFluidIndexState.indexBuffer, vertexWaveTextures, drawBatches.translucentFluidBatches, fallbacks,
        sceneCopyStateInOut.colorCopyTexture, sceneCopyStateInOut.depthCopyTexture, copyOpaqueScene,
        passInputs.depthWidthPixels, passInputs.depthHeightPixels, *passInputs.surfaceClipmap,
        *passInputs.volumetricCloudNoise, *passInputs.oceanWaveFieldTextures, *passInputs.atmosphereLookupTextures,
        *passInputs.surfaceUniforms, *passInputs.explorerView, passInputs.nearPlaneMeters, passInputs.farPlaneMeters,
        passInputs.useLinearHdrPipeline, passInputs.viewport);
}

} // namespace detail
} // namespace derivean::render::terrainTileManager
