#pragma once

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "gpu-fluid/constant/GpuFluidConstants.hpp"
#include "gpu-fluid/fn/AcquireGpuFluidPipelines.hpp"
#include "gpu-fluid/schema/GpuFluidSchemas.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::gpuFluid {

struct GpuFluidTranslucentPassInputs {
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
    SDL_GPUBuffer* staticMeshletIndexBuffer = nullptr;
    float nearPlaneMeters = 0.1f;
    float farPlaneMeters = 100000.0f;
    bool useLinearHdrPipeline = false;
    const SDL_Rect* viewport = nullptr;
};

struct GpuFluidOpaqueSceneCopyState {
    SDL_GPUTexture* colorCopyTexture = nullptr;
    SDL_GPUTexture* depthCopyTexture = nullptr;
    SDL_GPUTextureFormat colorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
    std::uint32_t widthPixels = 0U;
    std::uint32_t heightPixels = 0U;

    void release(SDL_GPUDevice* device) noexcept {
        device::releaseTextureIfValid(device, colorCopyTexture);
        device::releaseTextureIfValid(device, depthCopyTexture);
        colorFormat = SDL_GPU_TEXTUREFORMAT_INVALID;
        widthPixels = heightPixels = 0U;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        if (colorCopyTexture == nullptr || depthCopyTexture == nullptr || widthPixels == 0U || heightPixels == 0U) {
            return 0U;
        }
        const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
        return pixelCount * (4ULL + 8ULL);
    }
};

namespace detail {

[[nodiscard]] inline bool ensureOpaqueSceneCopyTextures(SDL_GPUDevice* device, std::uint32_t widthPixels,
                                                        std::uint32_t heightPixels, SDL_GPUTextureFormat colorFormat,
                                                        GpuFluidOpaqueSceneCopyState& stateInOut) noexcept {
    if (device == nullptr || widthPixels == 0U || heightPixels == 0U || colorFormat == SDL_GPU_TEXTUREFORMAT_INVALID) {
        return false;
    }
    if (stateInOut.colorCopyTexture != nullptr && stateInOut.depthCopyTexture != nullptr &&
        stateInOut.widthPixels == widthPixels && stateInOut.heightPixels == heightPixels &&
        stateInOut.colorFormat == colorFormat) {
        return true;
    }
    stateInOut.release(device);
    constexpr SDL_GPUTextureUsageFlags copyUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    stateInOut.colorCopyTexture = device::createTexture2d(device, widthPixels, heightPixels, colorFormat, copyUsage);
    stateInOut.depthCopyTexture =
        device::createTexture2d(device, widthPixels, heightPixels, gpuFluidDepthCopyFormat, copyUsage);
    if (stateInOut.colorCopyTexture == nullptr || stateInOut.depthCopyTexture == nullptr) {
        stateInOut.release(device);
        return false;
    }
    stateInOut.colorFormat = colorFormat;
    stateInOut.widthPixels = widthPixels;
    stateInOut.heightPixels = heightPixels;
    return true;
}

[[nodiscard]] inline bool recordOpaqueSceneDownsample(SDL_GPUCommandBuffer* commandBuffer,
                                                      SDL_GPUGraphicsPipeline* downsamplePipeline,
                                                      SDL_GPUTexture* colorSource, SDL_GPUTexture* colorDestination,
                                                      SDL_GPUTexture* depthSource, SDL_GPUTexture* depthDestination,
                                                      SDL_GPUSampler* linearClampSampler,
                                                      SDL_GPUSampler* nearestClampSampler) noexcept {
    const std::array<SDL_GPUColorTargetInfo, 2U> targetInformations{{
        {.texture = colorDestination, .load_op = SDL_GPU_LOADOP_DONT_CARE, .store_op = SDL_GPU_STOREOP_STORE},
        {.texture = depthDestination, .load_op = SDL_GPU_LOADOP_DONT_CARE, .store_op = SDL_GPU_STOREOP_STORE},
    }};
    SDL_GPURenderPass* pass = SDL_BeginGPURenderPass(commandBuffer, targetInformations.data(), 2U, nullptr);
    if (pass == nullptr) {
        return false;
    }
    SDL_BindGPUGraphicsPipeline(pass, downsamplePipeline);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> sourceBindings{{
        {colorSource, linearClampSampler},
        {depthSource, nearestClampSampler},
    }};
    SDL_BindGPUFragmentSamplers(pass, 0U, sourceBindings.data(), 2U);
    SDL_DrawGPUPrimitives(pass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(pass);
    return true;
}

[[nodiscard]] inline GpuTranslucentFluidPassUniforms buildTranslucentFluidPassUniforms(
    std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, bool hasOpaqueSceneCopies, const SDL_Rect* viewport,
    std::uint32_t visibleBaseOffset) noexcept {
    const bool hasCustomViewport = viewport != nullptr && viewport->w > 0 && viewport->h > 0;
    const glm::vec3 rawLookDirection{explorerView.look};
    const float lookLength = glm::length(rawLookDirection);
    const glm::vec3 lookUnit = lookLength > 1.0e-5f ? (rawLookDirection / lookLength) : glm::vec3{0.0f, 0.0f, -1.0f};
    const std::uint32_t viewportWidthPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->w) : targetWidthPixels;
    const std::uint32_t viewportHeightPixels =
        hasCustomViewport ? static_cast<std::uint32_t>(viewport->h) : targetHeightPixels;
    return GpuTranslucentFluidPassUniforms{
        .viewportOriginAndInverseDepthSize =
            {
                hasCustomViewport ? static_cast<float>(viewport->x) : 0.0f,
                hasCustomViewport ? static_cast<float>(viewport->y) : 0.0f,
                targetWidthPixels > 0U ? (1.0f / static_cast<float>(targetWidthPixels)) : 0.0f,
                targetHeightPixels > 0U ? (1.0f / static_cast<float>(targetHeightPixels)) : 0.0f,
            },
        .projectionNearFarAndOutputFlags =
            {
                nearPlaneMeters,
                farPlaneMeters,
                useLinearHdrPipeline ? 1.0f : 0.0f,
                hasOpaqueSceneCopies ? 1.0f : 0.0f,
            },
        .cameraLookChartAndReserved = {lookUnit, 0.0f},
        .viewportSizeAndOffsets = {visibleBaseOffset, viewportWidthPixels, viewportHeightPixels, 0U},
    };
}

} // namespace detail

} // namespace derivean::render::gpuFluid
