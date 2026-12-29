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
    SDL_GPUGraphicsPipeline* cdlodShadowDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* cdlodPrepassDepthPipeline = nullptr;

    SDL_GPUGraphicsPipeline* volumetricHdrDepthEqualPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricSdrDepthEqualPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricHdrDepthWritePipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricSdrDepthWritePipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricShadowDepthPipeline = nullptr;
    SDL_GPUGraphicsPipeline* volumetricPrepassDepthPipeline = nullptr;

    SDL_GPUGraphicsPipeline* opaqueFluidHdrPipeline = nullptr;
    SDL_GPUGraphicsPipeline* opaqueFluidSdrPipeline = nullptr;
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
        if (device == nullptr || linearClampSampler == nullptr) {
            return false;
        }
        cdlodHdrDepthEqualPipeline =
            acquireCdlodTerrainOpaquePipeline(graphicsDevice, world::hdrSceneTextureFormat, true);
        cdlodSdrDepthEqualPipeline = acquireCdlodTerrainOpaquePipeline(graphicsDevice, swapchainFormat, true);
        cdlodHdrDepthWritePipeline =
            acquireCdlodTerrainOpaquePipeline(graphicsDevice, world::hdrSceneTextureFormat, false);
        cdlodSdrDepthWritePipeline = acquireCdlodTerrainOpaquePipeline(graphicsDevice, swapchainFormat, false);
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
        volumetricShadowDepthPipeline =
            world::acquireVolumetricTerrainDepthPipeline(graphicsDevice, world::SurfaceDepthPassMode::ShadowCascade);
        volumetricPrepassDepthPipeline = world::acquireVolumetricTerrainDepthPipeline(
            graphicsDevice, world::SurfaceDepthPassMode::CameraDepthPrepass);

        opaqueFluidHdrPipeline =
            archetypeFluid::acquireOpaqueFluidPipeline(graphicsDevice, archetypeFluid::archetypeFluidHdrColorFormat);
        opaqueFluidSdrPipeline = archetypeFluid::acquireOpaqueFluidPipeline(graphicsDevice, swapchainFormat);
        translucentFluidHdrPipeline = archetypeFluid::acquireTranslucentFluidPipeline(
            graphicsDevice, archetypeFluid::archetypeFluidHdrColorFormat);
        translucentFluidSdrPipeline = archetypeFluid::acquireTranslucentFluidPipeline(graphicsDevice, swapchainFormat);
        downsampleHdrPipeline = archetypeFluid::acquireOpaqueSceneDownsamplePipeline(
            graphicsDevice, archetypeFluid::archetypeFluidHdrColorFormat);
        nearestClampSampler = archetypeFluid::createNearestClampFluidSampler(device);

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

        return cdlodHdrDepthEqualPipeline != nullptr && cdlodSdrDepthEqualPipeline != nullptr &&
               cdlodHdrDepthWritePipeline != nullptr && cdlodSdrDepthWritePipeline != nullptr &&
               cdlodShadowDepthPipeline != nullptr && cdlodPrepassDepthPipeline != nullptr &&
               volumetricHdrDepthEqualPipeline != nullptr && volumetricSdrDepthEqualPipeline != nullptr &&
               volumetricHdrDepthWritePipeline != nullptr && volumetricSdrDepthWritePipeline != nullptr &&
               volumetricShadowDepthPipeline != nullptr && volumetricPrepassDepthPipeline != nullptr &&
               opaqueFluidHdrPipeline != nullptr && opaqueFluidSdrPipeline != nullptr &&
               translucentFluidHdrPipeline != nullptr && translucentFluidSdrPipeline != nullptr &&
               downsampleHdrPipeline != nullptr && nearestClampSampler != nullptr &&
               fallbackColorTexture2d != nullptr && fallbackDepthTexture2d != nullptr &&
               fallbackTexture2dArray != nullptr && fallbackTexture3d != nullptr;
    }

    void release(SDL_GPUDevice* device) noexcept {
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackColorTexture2d);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackDepthTexture2d);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackTexture2dArray);
        archetypeFluid::releaseFluidTextureIfValid(device, fallbackTexture3d);
        if (device != nullptr && nearestClampSampler != nullptr) {
            SDL_ReleaseGPUSampler(device, nearestClampSampler);
        }
        *this = {};
    }

    [[nodiscard]] archetypeFluid::detail::FluidFallbackSamplersAndTextures fallbackView() const noexcept {
        return archetypeFluid::detail::FluidFallbackSamplersAndTextures{
            linearClampSampler,     nearestClampSampler,    fallbackColorTexture2d,
            fallbackDepthTexture2d, fallbackTexture2dArray, fallbackTexture3d,
        };
    }
};

} // namespace derivean::render::terrainTileManager::detail
