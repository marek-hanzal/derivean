#include "planet-surface/service/PlanetWaterSurfaceRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/AcquirePlanetWaterSurfacePipeline.hpp"
#include "planet-surface/fn/BuildPlanetWaterPassUniforms.hpp"
#include "planet-surface/fn/CreateWaterCopyResources.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "planet-surface/service/VolumetricCloudNoiseTextures.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"

#include <array>

namespace derivean::render::world {
namespace {

using engine::surfaceExplorer::cellsPerSurfaceChunkSide;
constexpr std::uint32_t surfaceBaseTriangleVertexCount = cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide * 6U;
constexpr std::uint32_t waterSurfaceTransitionVertexCount =
    surfaceBaseTriangleVertexCount + 4U * cellsPerSurfaceChunkSide * 3U;

[[nodiscard]] std::uint32_t countActiveWaterChunks(std::span<const WaterSurfaceDrawBatch> batches) noexcept {
    std::uint32_t totalWaterChunkCount = 0U;
    for (const WaterSurfaceDrawBatch& batch : batches) {
        if (batch.storageBuffer != nullptr && batch.waterChunkCount != 0U) {
            totalWaterChunkCount += batch.waterChunkCount;
        }
    }
    return totalWaterChunkCount;
}

} // namespace

PlanetWaterSurfaceRenderer::~PlanetWaterSurfaceRenderer() {
    release();
}

bool PlanetWaterSurfaceRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    swapchainFormat_ = graphicsDevice.swapchainFormat();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }

    hdrPipeline_ = acquirePlanetWaterSurfacePipeline(graphicsDevice, hdrSceneTextureFormat);
    sdrPipeline_ = acquirePlanetWaterSurfacePipeline(graphicsDevice, swapchainFormat_);
    depthCopyPipeline_ = acquireOpaqueDepthCopyPipeline(graphicsDevice);
    SDL_GPUSamplerCreateInfo samplerDescription{};
    samplerDescription.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerDescription.mag_filter = SDL_GPU_FILTER_NEAREST;
    samplerDescription.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerDescription.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerDescription.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    nearestClampSampler_ = SDL_CreateGPUSampler(device_, &samplerDescription);
    const SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    fallbackSceneColorTexture_ = createWaterPassTexture2d(device_, 1U, 1U, hdrSceneTextureFormat, fallbackUsage);
    fallbackDepthTexture_ = createWaterPassTexture2d(device_, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, fallbackUsage);
    fallbackTexturesInitialized_ = false;
    if (hdrPipeline_ == nullptr || sdrPipeline_ == nullptr || depthCopyPipeline_ == nullptr ||
        nearestClampSampler_ == nullptr || fallbackSceneColorTexture_ == nullptr || fallbackDepthTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void PlanetWaterSurfaceRenderer::releaseOpaqueSceneCopyTextures() noexcept {
    if (device_ != nullptr) {
        if (opaqueSceneCopyTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, opaqueSceneCopyTexture_);
        }
        if (opaqueDepthCopyTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, opaqueDepthCopyTexture_);
        }
    }
    opaqueSceneCopyTexture_ = nullptr;
    opaqueDepthCopyTexture_ = nullptr;
    copyColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    copyWidthPixels_ = 0U;
    copyHeightPixels_ = 0U;
}

void PlanetWaterSurfaceRenderer::release() noexcept {
    releaseOpaqueSceneCopyTextures();
    if (device_ != nullptr) {
        if (fallbackSceneColorTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, fallbackSceneColorTexture_);
        }
        if (fallbackDepthTexture_ != nullptr) {
            SDL_ReleaseGPUTexture(device_, fallbackDepthTexture_);
        }
        if (nearestClampSampler_ != nullptr) {
            SDL_ReleaseGPUSampler(device_, nearestClampSampler_);
        }
    }
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    hdrPipeline_ = nullptr;
    sdrPipeline_ = nullptr;
    depthCopyPipeline_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    fallbackSceneColorTexture_ = nullptr;
    fallbackDepthTexture_ = nullptr;
    fallbackTexturesInitialized_ = false;
}

bool PlanetWaterSurfaceRenderer::ensureOpaqueSceneCopyTextures(std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                               SDL_GPUTextureFormat colorFormat) noexcept {
    if (device_ == nullptr || widthPixels == 0U || heightPixels == 0U || colorFormat == SDL_GPU_TEXTUREFORMAT_INVALID) {
        return false;
    }
    if (opaqueSceneCopyTexture_ != nullptr && opaqueDepthCopyTexture_ != nullptr && copyWidthPixels_ == widthPixels &&
        copyHeightPixels_ == heightPixels && copyColorFormat_ == colorFormat) {
        return true;
    }

    releaseOpaqueSceneCopyTextures();
    opaqueSceneCopyTexture_ =
        createWaterPassTexture2d(device_, widthPixels, heightPixels, colorFormat, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    opaqueDepthCopyTexture_ =
        createWaterPassTexture2d(device_, widthPixels, heightPixels, SDL_GPU_TEXTUREFORMAT_R32_FLOAT,
                                 SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER);
    if (opaqueSceneCopyTexture_ == nullptr || opaqueDepthCopyTexture_ == nullptr) {
        releaseOpaqueSceneCopyTextures();
        return false;
    }
    copyColorFormat_ = colorFormat;
    copyWidthPixels_ = widthPixels;
    copyHeightPixels_ = heightPixels;
    return true;
}

bool PlanetWaterSurfaceRenderer::drawPass(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget,
                                          SDL_GPUTextureFormat colorFormat, SDL_GPUTexture* depthTarget,
                                          std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                          const SurfaceLightingClipmap& surfaceClipmap,
                                          const VolumetricCloudNoiseTextures& volumetricCloudNoise,
                                          const OceanWaveFieldTextures& oceanWaveFieldTextures,
                                          const engine::surfaceExplorer::SurfaceExplorerView& explorerView,
                                          float nearPlaneMeters, float farPlaneMeters, bool useLinearHdrPipeline,
                                          const std::optional<SDL_Rect>& viewport,
                                          std::span<const WaterSurfaceDrawBatch> batches) {
    if (countActiveWaterChunks(batches) == 0U) {
        return true;
    }
    if (graphicsDevice_ == nullptr || device_ == nullptr || commandBuffer == nullptr || colorTarget == nullptr ||
        depthTarget == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        return false;
    }

    const SDL_GPUTextureFormat resolvedColorFormat =
        colorFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? colorFormat
            : (useLinearHdrPipeline ? hdrSceneTextureFormat : swapchainFormat_);
    SDL_GPUGraphicsPipeline* pipeline =
        (useLinearHdrPipeline && resolvedColorFormat == hdrSceneTextureFormat)
            ? hdrPipeline_
            : ((!useLinearHdrPipeline && resolvedColorFormat == swapchainFormat_)
                   ? sdrPipeline_
                   : acquirePlanetWaterSurfacePipeline(*graphicsDevice_, resolvedColorFormat));
    if (pipeline == nullptr) {
        return false;
    }

    // Only copy opaque scene color & depth when drawing to the app-owned linear HDR texture with known full-target
    // dimensions; SDR swapchain drawables can be framebufferOnly on Metal, and depth copies use an R32_FLOAT fullscreen
    // render pass so D3D12 never issues CopyTextureRegion on an ALLOW_DEPTH_STENCIL resource.
    const bool copyOpaqueScene =
        useLinearHdrPipeline && targetWidthPixels > 0U && targetHeightPixels > 0U &&
        ensureOpaqueSceneCopyTextures(targetWidthPixels, targetHeightPixels, resolvedColorFormat);
    if (copyOpaqueScene) {
        if (!copyOpaqueSceneColorAndDepth(commandBuffer, depthCopyPipeline_, colorTarget, opaqueSceneCopyTexture_,
                                          depthTarget, opaqueDepthCopyTexture_, nearestClampSampler_, targetWidthPixels,
                                          targetHeightPixels)) {
            return false;
        }
    } else if (!fallbackTexturesInitialized_) {
        if (!clearSinglePixelFallbackTexture(commandBuffer, fallbackSceneColorTexture_) ||
            !clearSinglePixelFallbackTexture(commandBuffer, fallbackDepthTexture_)) {
            return false;
        }
        fallbackTexturesInitialized_ = true;
    }

    const SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = colorTarget, .load_op = SDL_GPU_LOADOP_LOAD, .store_op = SDL_GPU_STOREOP_STORE};
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = depthTarget, .load_op = SDL_GPU_LOADOP_LOAD, .store_op = SDL_GPU_STOREOP_STORE};
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return false;
    }

    if (viewport && viewport->w > 0 && viewport->h > 0) {
        const SDL_GPUViewport gpuViewport{static_cast<float>(viewport->x),
                                          static_cast<float>(viewport->y),
                                          static_cast<float>(viewport->w),
                                          static_cast<float>(viewport->h),
                                          0.0f,
                                          1.0f};
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &*viewport);
    }

    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    surfaceClipmap.bind(renderPass);
    volumetricCloudNoise.bind(renderPass, 3U);
    oceanWaveFieldTextures.bind(renderPass, 5U);
    const std::array<SDL_GPUTextureSamplerBinding, 2U> opaqueSceneBindings{{
        {copyOpaqueScene ? opaqueSceneCopyTexture_ : fallbackSceneColorTexture_, linearClampSampler_},
        {copyOpaqueScene ? opaqueDepthCopyTexture_ : fallbackDepthTexture_, nearestClampSampler_},
    }};
    SDL_BindGPUFragmentSamplers(renderPass, 7U, opaqueSceneBindings.data(),
                                static_cast<std::uint32_t>(opaqueSceneBindings.size()));

    const PlanetWaterPassUniforms baseWaterPassUniforms = buildPlanetWaterPassUniforms(
        copyOpaqueScene ? targetWidthPixels : 0U, copyOpaqueScene ? targetHeightPixels : 0U, explorerView,
        nearPlaneMeters, farPlaneMeters, useLinearHdrPipeline, copyOpaqueScene, viewport);
    for (const WaterSurfaceDrawBatch& batch : batches) {
        if (batch.storageBuffer == nullptr || batch.waterChunkCount == 0U) {
            continue;
        }
        PlanetWaterPassUniforms waterPassUniforms = baseWaterPassUniforms;
        waterPassUniforms.waterGeometryOffsets.x = batch.waterOffsetWords;
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &batch.storageBuffer, 1U);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &batch.uniforms, sizeof(batch.uniforms));
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &waterPassUniforms, sizeof(waterPassUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &batch.uniforms, sizeof(batch.uniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &waterPassUniforms, sizeof(waterPassUniforms));
        SDL_DrawGPUPrimitives(renderPass, waterSurfaceTransitionVertexCount, batch.waterChunkCount, 0U, 0U);
    }

    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::render::world
