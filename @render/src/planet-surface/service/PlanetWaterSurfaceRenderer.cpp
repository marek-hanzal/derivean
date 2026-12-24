#include "planet-surface/service/PlanetWaterSurfaceRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "planet-surface/fn/AcquirePlanetWaterSurfacePipeline.hpp"
#include "planet-surface/fn/BuildPlanetWaterPassUniforms.hpp"
#include "planet-surface/fn/CreateWaterCopyResources.hpp"
#include "planet-surface/service/AtmosphereLookupTextures.hpp"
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

    hdrPipeline_ = acquirePlanetWaterSurfacePipeline(graphicsDevice, hdrSceneTextureFormat,
                                                     PlanetWaterSurfacePipelineKind::Shoreline);
    sdrPipeline_ =
        acquirePlanetWaterSurfacePipeline(graphicsDevice, swapchainFormat_, PlanetWaterSurfacePipelineKind::Shoreline);
    hdrInteriorPipeline_ = acquirePlanetWaterSurfacePipeline(graphicsDevice, hdrSceneTextureFormat,
                                                             PlanetWaterSurfacePipelineKind::Interior);
    sdrInteriorPipeline_ =
        acquirePlanetWaterSurfacePipeline(graphicsDevice, swapchainFormat_, PlanetWaterSurfacePipelineKind::Interior);
    depthCopyPipeline_ = acquireOpaqueDepthCopyPipeline(graphicsDevice, hdrSceneTextureFormat);
    nearestClampSampler_ = createNearestClampWaterSampler(device_);
    const SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    fallbackSceneColorTexture_ = createWaterPassTexture2d(device_, 1U, 1U, hdrSceneTextureFormat, fallbackUsage);
    fallbackDepthTexture_ =
        createWaterPassTexture2d(device_, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT, fallbackUsage);
    fallbackTexturesInitialized_ = hasPendingFallbackTextureInitialization_ = false;
    if (hdrPipeline_ == nullptr || sdrPipeline_ == nullptr || hdrInteriorPipeline_ == nullptr ||
        sdrInteriorPipeline_ == nullptr || depthCopyPipeline_ == nullptr || nearestClampSampler_ == nullptr ||
        fallbackSceneColorTexture_ == nullptr || fallbackDepthTexture_ == nullptr) {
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
    hdrPipeline_ = sdrPipeline_ = hdrInteriorPipeline_ = sdrInteriorPipeline_ = depthCopyPipeline_ = nullptr;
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
    const SDL_GPUTextureUsageFlags copyUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    opaqueSceneCopyTexture_ = createWaterPassTexture2d(device_, widthPixels, heightPixels, colorFormat, copyUsage);
    opaqueDepthCopyTexture_ =
        createWaterPassTexture2d(device_, widthPixels, heightPixels, SDL_GPU_TEXTUREFORMAT_R32G32_FLOAT, copyUsage);
    if (opaqueSceneCopyTexture_ == nullptr || opaqueDepthCopyTexture_ == nullptr) {
        releaseOpaqueSceneCopyTextures();
        return false;
    }
    copyColorFormat_ = colorFormat;
    copyWidthPixels_ = widthPixels;
    copyHeightPixels_ = heightPixels;
    return true;
}

bool PlanetWaterSurfaceRenderer::drawPass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget, SDL_GPUTextureFormat colorFormat,
    SDL_GPUTexture* depthTarget, std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
    const SurfaceLightingClipmap& surfaceClipmap, const VolumetricCloudNoiseTextures& volumetricCloudNoise,
    const OceanWaveFieldTextures& oceanWaveFieldTextures, const AtmosphereLookupTextures& atmosphereLookupTextures,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, const std::optional<SDL_Rect>& viewport,
    std::span<const WaterSurfaceDrawBatch> batches) {
    if (countActiveWaterSurfaceDrawItems(batches) == 0U) {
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
    SDL_GPUGraphicsPipeline* shorelinePipeline =
        resolvePlanetWaterSurfacePipeline(*graphicsDevice_, useLinearHdrPipeline, resolvedColorFormat, swapchainFormat_,
                                          hdrPipeline_, sdrPipeline_, PlanetWaterSurfacePipelineKind::Shoreline);
    SDL_GPUGraphicsPipeline* interiorPipeline = resolvePlanetWaterSurfacePipeline(
        *graphicsDevice_, useLinearHdrPipeline, resolvedColorFormat, swapchainFormat_, hdrInteriorPipeline_,
        sdrInteriorPipeline_, PlanetWaterSurfacePipelineKind::Interior);
    if (shorelinePipeline == nullptr || interiorPipeline == nullptr) {
        return false;
    }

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
    applyOptionalWaterPassViewport(renderPass, viewport);

    const std::array<SDL_GPUTextureSamplerBinding, 2U> opaqueSceneBindings{{
        {copyOpaqueScene ? opaqueSceneCopyTexture_ : fallbackSceneColorTexture_, linearClampSampler_},
        {copyOpaqueScene ? opaqueDepthCopyTexture_ : fallbackDepthTexture_, nearestClampSampler_},
    }};
    const AtmosphereLookupSamplingUniforms lookupUniforms = atmosphereLookupTextures.samplingUniforms();
    SDL_PushGPUFragmentUniformData(commandBuffer, 2U, &lookupUniforms, sizeof(lookupUniforms));
    const PlanetWaterPassUniforms baseWaterPassUniforms = buildPlanetWaterPassUniforms(
        copyOpaqueScene ? targetWidthPixels : 0U, copyOpaqueScene ? targetHeightPixels : 0U, explorerView,
        nearPlaneMeters, farPlaneMeters, useLinearHdrPipeline, copyOpaqueScene, viewport);

    SDL_GPUGraphicsPipeline* activePipeline = nullptr;
    const auto drawWaterGeometryMode = [&](SDL_GPUGraphicsPipeline* targetPipeline, std::uint32_t offsetWords,
                                           std::uint32_t geometryMode, std::uint32_t vertexCount,
                                           std::uint32_t instanceCount) noexcept {
        if (instanceCount == 0U) {
            return;
        }
        if (activePipeline != targetPipeline) {
            SDL_BindGPUGraphicsPipeline(renderPass, targetPipeline);
            surfaceClipmap.bind(renderPass);
            volumetricCloudNoise.bind(renderPass, 3U);
            oceanWaveFieldTextures.bind(renderPass, 5U);
            SDL_BindGPUFragmentSamplers(renderPass, 7U, opaqueSceneBindings.data(), 2U);
            atmosphereLookupTextures.bind(renderPass, 9U);
            activePipeline = targetPipeline;
        }
        PlanetWaterPassUniforms waterPassUniforms = baseWaterPassUniforms;
        waterPassUniforms.waterGeometryOffsets.x = offsetWords;
        waterPassUniforms.waterGeometryOffsets.w = geometryMode;
        SDL_PushGPUVertexUniformData(commandBuffer, 1U, &waterPassUniforms, sizeof(waterPassUniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &waterPassUniforms, sizeof(waterPassUniforms));
        SDL_DrawGPUPrimitives(renderPass, vertexCount, instanceCount, 0U, 0U);
    };
    for (const WaterSurfaceDrawBatch& batch : batches) {
        if (batch.storageBuffer == nullptr) {
            continue;
        }
        if (batch.interiorWaterChunkCount == 0U && batch.shorelineWaterChunkCount == 0U &&
            batch.waterVoxelRoofChunkCount == 0U && batch.waterWallCount == 0U) {
            continue;
        }
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &batch.storageBuffer, 1U);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &batch.uniforms, sizeof(batch.uniforms));
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &batch.uniforms, sizeof(batch.uniforms));
        drawWaterGeometryMode(interiorPipeline, batch.waterVoxelRoofOffsetWords, 1U, waterSurfaceTransitionVertexCount,
                              batch.waterVoxelRoofChunkCount);
        drawWaterGeometryMode(interiorPipeline, batch.waterWallOffsetWords, 2U, 6U, batch.waterWallCount);
        drawWaterGeometryMode(interiorPipeline, batch.interiorWaterOffsetWords, 0U, waterSurfaceTransitionVertexCount,
                              batch.interiorWaterChunkCount);
        drawWaterGeometryMode(shorelinePipeline, batch.shorelineWaterOffsetWords, 0U, waterSurfaceTransitionVertexCount,
                              batch.shorelineWaterChunkCount);
    }
    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::render::world
