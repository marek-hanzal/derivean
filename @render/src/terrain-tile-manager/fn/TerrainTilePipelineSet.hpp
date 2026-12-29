#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/AcquireArchetypeFluidPipelines.hpp"
#include "archetype-fluid/fn/ArchetypeFluidDrawDispatch.hpp"
#include "archetype-fluid/fn/ArchetypeFluidResourceHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "surface-volumetric-terrain/fn/AcquireVolumetricTerrainPipelines.hpp"
#include "terrain-tile-manager/fn/AcquireCdlodTerrainPipelines.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::terrainTileManager::detail {

struct TerrainTilePipelineAndFallbackState {
    SDL_GPUGraphicsPipeline* cdlodHdrDepthEqualPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodSdrDepthEqualPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodHdrDepthWritePipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodSdrDepthWritePipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodHdrDepthEqualFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodSdrDepthEqualFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodHdrDepthWriteFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodSdrDepthWriteFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodShadowDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodPrepassDepthPipeline = nullptr;

    SDL_GPUGraphicsPipeline* volumetricHdrDepthEqualPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricSdrDepthEqualPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricHdrDepthWritePipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricSdrDepthWritePipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricHdrDepthEqualFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricSdrDepthEqualFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricHdrDepthWriteFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricSdrDepthWriteFastFroxelPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricShadowDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricPrepassDepthPipeline = nullptr;

    SDL_GPUGraphicsPipeline* opaqueFluidHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* opaqueFluidSdrPipeline = nullptr;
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
        cdlodHdrDepthEqualPipeline =
            acquireCdlodTerrainOpaquePipeline(graphicsDevice, world::hdrSceneTextureFormat, true);
        cdlodSdrDepthEqualPipeline = acquireCdlodTerrainOpaquePipeline(graphicsDevice, swapchainFormat, true);
        cdlodHdrDepthWritePipeline =
            acquireCdlodTerrainOpaquePipeline(graphicsDevice, world::hdrSceneTextureFormat, false);
        cdlodSdrDepthWritePipeline = acquireCdlodTerrainOpaquePipeline(graphicsDevice, swapchainFormat, false);
        cdlodHdrDepthEqualFastFroxelPipeline =
            acquireCdlodTerrainTerrestrialFroxelPipeline(graphicsDevice, world::hdrSceneTextureFormat, true);
        cdlodSdrDepthEqualFastFroxelPipeline =
            acquireCdlodTerrainTerrestrialFroxelPipeline(graphicsDevice, swapchainFormat, true);
        cdlodHdrDepthWriteFastFroxelPipeline =
            acquireCdlodTerrainTerrestrialFroxelPipeline(graphicsDevice, world::hdrSceneTextureFormat, false);
        cdlodSdrDepthWriteFastFroxelPipeline =
            acquireCdlodTerrainTerrestrialFroxelPipeline(graphicsDevice, swapchainFormat, false);
        cdlodShadowDepthPipeline =
            acquireCdlodTerrainDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::ShadowCascade);
        cdlodPrepassDepthPipeline =
            acquireCdlodTerrainDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::CameraDepthPrepass);

        volumetricHdrDepthEqualPipeline =
            acquireVolumetricTerrainPrepassEqualPipeline(graphicsDevice, world::hdrSceneTextureFormat);
        volumetricSdrDepthEqualPipeline = acquireVolumetricTerrainPrepassEqualPipeline(graphicsDevice, swapchainFormat);
        volumetricHdrDepthWritePipeline =
            world::acquireVolumetricTerrainOpaquePipeline(graphicsDevice, world::hdrSceneTextureFormat);
        volumetricSdrDepthWritePipeline =
            world::acquireVolumetricTerrainOpaquePipeline(graphicsDevice, swapchainFormat);
        volumetricHdrDepthEqualFastFroxelPipeline =
            acquireVolumetricTerrainTerrestrialFroxelPipeline(graphicsDevice, world::hdrSceneTextureFormat, true);
        volumetricSdrDepthEqualFastFroxelPipeline =
            acquireVolumetricTerrainTerrestrialFroxelPipeline(graphicsDevice, swapchainFormat, true);
        volumetricHdrDepthWriteFastFroxelPipeline =
            acquireVolumetricTerrainTerrestrialFroxelPipeline(graphicsDevice, world::hdrSceneTextureFormat, false);
        volumetricSdrDepthWriteFastFroxelPipeline =
            acquireVolumetricTerrainTerrestrialFroxelPipeline(graphicsDevice, swapchainFormat, false);
        volumetricShadowDepthPipeline =
            acquireVolumetricTerrainDepthOnlyPipeline(graphicsDevice, world::SurfaceDepthPassMode::ShadowCascade);
        volumetricPrepassDepthPipeline =
            acquireVolumetricTerrainDepthOnlyPipeline(graphicsDevice, world::SurfaceDepthPassMode::CameraDepthPrepass);

        opaqueFluidHdrPipeline =
            archetypeFluid::acquireOpaqueFluidPipeline(graphicsDevice, archetypeFluid::archetypeFluidHdrColorFormat);
        opaqueFluidSdrPipeline = archetypeFluid::acquireOpaqueFluidPipeline(graphicsDevice, swapchainFormat);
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
            cdlodHdrDepthEqualPipeline != nullptr && cdlodSdrDepthEqualPipeline != nullptr &&
            cdlodHdrDepthWritePipeline != nullptr && cdlodSdrDepthWritePipeline != nullptr &&
            cdlodHdrDepthEqualFastFroxelPipeline != nullptr && cdlodSdrDepthEqualFastFroxelPipeline != nullptr &&
            cdlodHdrDepthWriteFastFroxelPipeline != nullptr && cdlodSdrDepthWriteFastFroxelPipeline != nullptr &&
            cdlodShadowDepthPipeline != nullptr && cdlodPrepassDepthPipeline != nullptr &&
            volumetricHdrDepthEqualPipeline != nullptr && volumetricSdrDepthEqualPipeline != nullptr &&
            volumetricHdrDepthWritePipeline != nullptr && volumetricSdrDepthWritePipeline != nullptr &&
            volumetricHdrDepthEqualFastFroxelPipeline != nullptr &&
            volumetricSdrDepthEqualFastFroxelPipeline != nullptr &&
            volumetricHdrDepthWriteFastFroxelPipeline != nullptr &&
            volumetricSdrDepthWriteFastFroxelPipeline != nullptr && volumetricShadowDepthPipeline != nullptr &&
            volumetricPrepassDepthPipeline != nullptr && opaqueFluidHdrPipeline != nullptr &&
            opaqueFluidSdrPipeline != nullptr && opaqueFluidShadowDepthPipeline != nullptr &&
            opaqueFluidPrepassDepthPipeline != nullptr && translucentFluidHdrPipeline != nullptr &&
            translucentFluidSdrPipeline != nullptr && downsampleHdrPipeline != nullptr &&
            fallbackColorTexture2d != nullptr && fallbackDepthTexture2d != nullptr &&
            fallbackTexture2dArray != nullptr && fallbackTexture3d != nullptr;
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
            .cdlodHdrDepthEqualPipeline = cdlodHdrDepthEqualPipeline,
            .cdlodSdrDepthEqualPipeline = cdlodSdrDepthEqualPipeline,
            .cdlodHdrDepthEqualFastFroxelPipeline = cdlodHdrDepthEqualFastFroxelPipeline,
            .cdlodSdrDepthEqualFastFroxelPipeline = cdlodSdrDepthEqualFastFroxelPipeline,
            .cdlodHdrDepthWriteFastFroxelPipeline = cdlodHdrDepthWriteFastFroxelPipeline,
            .cdlodSdrDepthWriteFastFroxelPipeline = cdlodSdrDepthWriteFastFroxelPipeline,
            .volumetricHdrDepthEqualFastFroxelPipeline = volumetricHdrDepthEqualFastFroxelPipeline,
            .volumetricSdrDepthEqualFastFroxelPipeline = volumetricSdrDepthEqualFastFroxelPipeline,
            .volumetricHdrDepthWriteFastFroxelPipeline = volumetricHdrDepthWriteFastFroxelPipeline,
            .volumetricSdrDepthWriteFastFroxelPipeline = volumetricSdrDepthWriteFastFroxelPipeline,
        };
    }
};

} // namespace derivean::render::terrainTileManager::detail
