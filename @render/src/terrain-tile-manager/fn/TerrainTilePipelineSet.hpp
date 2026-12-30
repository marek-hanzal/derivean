#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/AcquireArchetypeFluidPipelines.hpp"
#include "archetype-fluid/fn/ArchetypeFluidDrawDispatch.hpp"
#include "archetype-fluid/fn/ArchetypeFluidResourceHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "terrain-tile-manager/fn/AcquireCdlodTerrainPipelines.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::terrainTileManager::detail {

struct TerrainTilePipelineAndFallbackState {
    SDL_GPUGraphicsPipeline* cdlodShadowDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodPrepassDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricShadowDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricPrepassDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* opaqueFluidShadowDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* opaqueFluidPrepassDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* translucentFluidHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* translucentFluidSdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* downsampleHdrPipeline = nullptr;

    SDL_GPUSampler* linearClampSampler = nullptr;
    SDL_GPUSampler* nearestClampSampler = nullptr;
    SDL_GPUTexture* fallbackColorTexture2d = nullptr;
    SDL_GPUTexture* fallbackDepthTexture2d = nullptr;
    SDL_GPUTexture* fallbackTexture2dArray = nullptr;
    SDL_GPUTexture* fallbackTexture3d = nullptr;
    bool fallbackTexturesInitialized = false;
    bool hasPendingFallbackInitialization = false;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice, SDL_GPUDevice* device,
                                  SDL_GPUTextureFormat swapchainFormat) {
        linearClampSampler = graphicsDevice.linearClampSampler();
        nearestClampSampler = graphicsDevice.nearestClampSampler();
        if (device == nullptr || linearClampSampler == nullptr || nearestClampSampler == nullptr) {
            return false;
        }
        cdlodShadowDepthPipeline =
            acquireCdlodTerrainDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::ShadowCascade);
        cdlodPrepassDepthPipeline =
            acquireCdlodTerrainDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::CameraDepthPrepass);
        volumetricShadowDepthPipeline =
            acquireVolumetricTerrainDepthOnlyPipeline(graphicsDevice, world::SurfaceDepthPassMode::ShadowCascade);
        volumetricPrepassDepthPipeline =
            acquireVolumetricTerrainDepthOnlyPipeline(graphicsDevice, world::SurfaceDepthPassMode::CameraDepthPrepass);
        opaqueFluidShadowDepthPipeline =
            archetypeFluid::acquireOpaqueFluidDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::ShadowCascade);
        opaqueFluidPrepassDepthPipeline = archetypeFluid::acquireOpaqueFluidDepthPipeline(
            graphicsDevice, world::SurfaceDepthPassMode::CameraDepthPrepass);
        translucentFluidHdrPipeline = archetypeFluid::acquireTranslucentFluidPipeline(
            graphicsDevice, archetypeFluid::archetypeFluidHdrColorFormat);
        translucentFluidSdrPipeline = archetypeFluid::acquireTranslucentFluidPipeline(graphicsDevice, swapchainFormat);
        downsampleHdrPipeline = archetypeFluid::acquireOpaqueSceneDownsamplePipeline(
            graphicsDevice, archetypeFluid::archetypeFluidHdrColorFormat);

        constexpr SDL_GPUTextureUsageFlags fallbackUsage =
            SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
        fallbackColorTexture2d = archetypeFluid::createFluidTexture2d(
            device, 1U, 1U, archetypeFluid::archetypeFluidHdrColorFormat, fallbackUsage);
        fallbackDepthTexture2d = archetypeFluid::createFluidTexture2d(
            device, 1U, 1U, archetypeFluid::archetypeFluidDepthCopyFormat, fallbackUsage);
        fallbackTexture2dArray =
            archetypeFluid::createFallbackFluidTexture2dArray(device, archetypeFluid::archetypeFluidHdrColorFormat);
        fallbackTexture3d =
            archetypeFluid::createFallbackFluidTexture3d(device, archetypeFluid::archetypeFluidHdrColorFormat);
        fallbackTexturesInitialized = hasPendingFallbackInitialization = false;

        const bool initialized =
            cdlodShadowDepthPipeline != nullptr && cdlodPrepassDepthPipeline != nullptr &&
            volumetricShadowDepthPipeline != nullptr && volumetricPrepassDepthPipeline != nullptr &&
            opaqueFluidShadowDepthPipeline != nullptr && opaqueFluidPrepassDepthPipeline != nullptr &&
            translucentFluidHdrPipeline != nullptr && translucentFluidSdrPipeline != nullptr &&
            downsampleHdrPipeline != nullptr && fallbackColorTexture2d != nullptr &&
            fallbackDepthTexture2d != nullptr && fallbackTexture2dArray != nullptr && fallbackTexture3d != nullptr;
        if (initialized) {
            registerOpaqueFluidDepthPipeline(cdlodShadowDepthPipeline, opaqueFluidShadowDepthPipeline);
            registerOpaqueFluidDepthPipeline(cdlodPrepassDepthPipeline, opaqueFluidPrepassDepthPipeline);
        }
        return initialized;
    }

    void release(SDL_GPUDevice* device) noexcept {
        unregisterOpaqueFluidDepthPipeline(cdlodShadowDepthPipeline);
        unregisterOpaqueFluidDepthPipeline(cdlodPrepassDepthPipeline);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackColorTexture2d);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackDepthTexture2d);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackTexture2dArray);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackTexture3d);
        *this = {};
    }

    [[nodiscard]] archetypeFluid::detail::FluidFallbackSamplersAndTextures fallbackView() const noexcept {
        return archetypeFluid::detail::FluidFallbackSamplersAndTextures{
            .linearClampSampler = linearClampSampler,
            .nearestClampSampler = nearestClampSampler,
            .fallbackColorTexture2d = fallbackColorTexture2d,
            .fallbackDepthTexture2d = fallbackDepthTexture2d,
            .fallbackTexture2dArray = fallbackTexture2dArray,
            .fallbackTexture3d = fallbackTexture3d,
        };
    }
};

} // namespace derivean::render::terrainTileManager::detail
