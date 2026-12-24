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

#include <algorithm>
#include <array>

namespace derivean::render::world {
namespace {

using engine::surfaceExplorer::cellsPerSurfaceChunkSide;
constexpr std::uint32_t surfaceBaseTriangleVertexCount = cellsPerSurfaceChunkSide * cellsPerSurfaceChunkSide * 6U;
constexpr std::uint32_t waterSurfaceTransitionVertexCount =
    surfaceBaseTriangleVertexCount + 4U * cellsPerSurfaceChunkSide * 3U;

[[nodiscard]] std::uint32_t countActiveWaterDrawItems(std::span<const WaterSurfaceDrawBatch> batches) noexcept {
    std::uint32_t totalWaterDrawItems = 0U;
    for (const WaterSurfaceDrawBatch& batch : batches) {
        if (batch.storageBuffer != nullptr) {
            totalWaterDrawItems += batch.waterChunkCount + batch.waterVoxelRoofChunkCount + batch.waterWallCount;
        }
    }
    return totalWaterDrawItems;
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
    depthCopyPipeline_ = acquireOpaqueDepthCopyPipeline(graphicsDevice, hdrSceneTextureFormat);
    nearestClampSampler_ = createNearestClampWaterSampler(device_);
    const SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    fallbackSceneColorTexture_ = createWaterPassTexture2d(device_, 1U, 1U, hdrSceneTextureFormat, fallbackUsage);
    fallbackDepthTexture_ = createWaterPassTexture2d(device_, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, fallbackUsage);
    fallbackTexturesInitialized_ = false;
    hasPendingFallbackTextureInitialization_ = false;
    if (hdrPipeline_ == nullptr || sdrPipeline_ == nullptr || depthCopyPipeline_ == nullptr ||
        nearestClampSampler_ == nullptr || fallbackSceneColorTexture_ == nullptr || fallbackDepthTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void PlanetWaterSurfaceRenderer::releaseOpaqueSceneCopyTextures() noexcept {
    releaseWaterPassTextureIfValid(device_, opaqueSceneCopyTexture_);
    releaseWaterPassTextureIfValid(device_, opaqueDepthCopyTexture_);
    copyColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    copyWidthPixels_ = copyHeightPixels_ = 0U;
}

void PlanetWaterSurfaceRenderer::release() noexcept {
    releaseOpaqueSceneCopyTextures();
    releaseWaterPassTextureIfValid(device_, fallbackSceneColorTexture_);
    releaseWaterPassTextureIfValid(device_, fallbackDepthTexture_);
    if (device_ != nullptr && nearestClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(device_, nearestClampSampler_);
    }
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    hdrPipeline_ = sdrPipeline_ = depthCopyPipeline_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    fallbackTexturesInitialized_ = hasPendingFallbackTextureInitialization_ = false;
}

void PlanetWaterSurfaceRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingFallbackTextureInitialization_) {
        fallbackTexturesInitialized_ = true;
    }
    hasPendingFallbackTextureInitialization_ = false;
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
    const SDL_GPUTextureUsageFlags halfResolutionCopyUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    opaqueSceneCopyTexture_ =
        createWaterPassTexture2d(device_, widthPixels, heightPixels, colorFormat, halfResolutionCopyUsage);
    opaqueDepthCopyTexture_ = createWaterPassTexture2d(device_, widthPixels, heightPixels,
                                                       SDL_GPU_TEXTUREFORMAT_R32_FLOAT, halfResolutionCopyUsage);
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
    if (countActiveWaterDrawItems(batches) == 0U) {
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

    // Downsample opaque scene color & reversed-Z depth to half resolution in a single MRT render pass when drawing
    // to the app-owned linear HDR texture (4x less bandwidth, zero full-res blit, and D3D12 depth-stencil safe).
    const std::uint32_t halfWidthPixels = std::max(1U, (targetWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (targetHeightPixels + 1U) / 2U);
    SDL_GPUGraphicsPipeline* downsamplePipeline =
        resolvedColorFormat == hdrSceneTextureFormat
            ? depthCopyPipeline_
            : acquireOpaqueDepthCopyPipeline(*graphicsDevice_, resolvedColorFormat);
    const bool copyOpaqueScene = useLinearHdrPipeline && targetWidthPixels > 0U && targetHeightPixels > 0U &&
                                 downsamplePipeline != nullptr &&
                                 ensureOpaqueSceneCopyTextures(halfWidthPixels, halfHeightPixels, resolvedColorFormat);
    if (copyOpaqueScene) {
        if (!downsampleOpaqueSceneColorAndDepth(commandBuffer, downsamplePipeline, colorTarget, opaqueSceneCopyTexture_,
                                                depthTarget, opaqueDepthCopyTexture_, linearClampSampler_,
                                                nearestClampSampler_)) {
            return false;
        }
    } else if (!fallbackTexturesInitialized_) {
        if (!clearSinglePixelFallbackTexture(commandBuffer, fallbackSceneColorTexture_) ||
            !clearSinglePixelFallbackTexture(commandBuffer, fallbackDepthTexture_)) {
            return false;
        }
        hasPendingFallbackTextureInitialization_ = true;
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
    const auto drawWaterGeometryMode = [&](std::uint32_t offsetWords, std::uint32_t geometryMode,
                                           std::uint32_t vertexCount, std::uint32_t instanceCount) noexcept {
        if (instanceCount == 0U) {
            return;
        }
        PlanetWaterPassUniforms waterPassUniforms = baseWaterPassUniforms;
        waterPassUniforms.waterGeometryOffsets.x = offsetWords;
        waterPassUniforms.waterGeometryOffsets.w = geometryMode;
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &waterPassUniforms, sizeof(waterPassUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &waterPassUniforms, sizeof(waterPassUniforms));
        SDL_DrawGPUPrimitives(renderPass, vertexCount, instanceCount, 0U, 0U);
    };
    for (const WaterSurfaceDrawBatch& batch : batches) {
        if (batch.storageBuffer == nullptr ||
            (batch.waterChunkCount == 0U && batch.waterVoxelRoofChunkCount == 0U && batch.waterWallCount == 0U)) {
            continue;
        }
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &batch.storageBuffer, 1U);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &batch.uniforms, sizeof(batch.uniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &batch.uniforms, sizeof(batch.uniforms));
        drawWaterGeometryMode(batch.waterVoxelRoofOffsetWords, 1U, waterSurfaceTransitionVertexCount,
                              batch.waterVoxelRoofChunkCount);
        drawWaterGeometryMode(batch.waterWallOffsetWords, 2U, 6U, batch.waterWallCount);
        drawWaterGeometryMode(batch.waterOffsetWords, 0U, waterSurfaceTransitionVertexCount, batch.waterChunkCount);
    }

    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::render::world
