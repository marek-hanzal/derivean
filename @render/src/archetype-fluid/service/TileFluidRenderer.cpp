#include "archetype-fluid/service/TileFluidRenderer.hpp"

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/AcquireArchetypeFluidPipelines.hpp"
#include "archetype-fluid/fn/ArchetypeFluidDrawDispatch.hpp"
#include "archetype-fluid/fn/ArchetypeFluidResourceHelpers.hpp"
#include "archetype-fluid/fn/TileFluidGpuArenaOperations.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/constant/SurfaceUploadBudgetConstants.hpp"

#include <algorithm>

namespace derivean::render::archetypeFluid {

TileFluidRenderer::~TileFluidRenderer() {
    release();
}

bool TileFluidRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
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

    opaqueHdrPipeline_ = acquireOpaqueFluidPipeline(graphicsDevice, archetypeFluidHdrColorFormat);
    opaqueSdrPipeline_ = acquireOpaqueFluidPipeline(graphicsDevice, swapchainFormat_);
    translucentHdrPipeline_ = acquireTranslucentFluidPipeline(graphicsDevice, archetypeFluidHdrColorFormat);
    translucentSdrPipeline_ = acquireTranslucentFluidPipeline(graphicsDevice, swapchainFormat_);
    downsampleHdrPipeline_ = acquireOpaqueSceneDownsamplePipeline(graphicsDevice, archetypeFluidHdrColorFormat);
    nearestClampSampler_ = createNearestClampFluidSampler(device_);

    constexpr SDL_GPUTextureUsageFlags fallbackUsage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    fallbackColorTexture2d_ = createFluidTexture2d(device_, 1U, 1U, archetypeFluidHdrColorFormat, fallbackUsage);
    fallbackDepthTexture2d_ = createFluidTexture2d(device_, 1U, 1U, archetypeFluidDepthCopyFormat, fallbackUsage);
    fallbackTexture2dArray_ = createFallbackFluidTexture2dArray(device_, archetypeFluidHdrColorFormat);
    fallbackTexture3d_ = createFallbackFluidTexture3d(device_, archetypeFluidHdrColorFormat);
    fallbackTexturesInitialized_ = hasPendingFallbackInitialization_ = false;

    if (opaqueHdrPipeline_ == nullptr || opaqueSdrPipeline_ == nullptr || translucentHdrPipeline_ == nullptr ||
        translucentSdrPipeline_ == nullptr || downsampleHdrPipeline_ == nullptr || nearestClampSampler_ == nullptr ||
        fallbackColorTexture2d_ == nullptr || fallbackDepthTexture2d_ == nullptr ||
        fallbackTexture2dArray_ == nullptr || fallbackTexture3d_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void TileFluidRenderer::releaseOpaqueSceneCopyTextures() noexcept {
    releaseFluidTextureIfValid(device_, opaqueSceneCopyTexture_);
    releaseFluidTextureIfValid(device_, opaqueDepthCopyTexture_);
    copyColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    copyWidthPixels_ = copyHeightPixels_ = 0U;
}

void TileFluidRenderer::release() noexcept {
    releaseOpaqueSceneCopyTextures();
    releaseTileFluidGpuArena(device_, opaqueArena_);
    releaseTileFluidGpuArena(device_, translucentArena_);
    releaseFluidTextureIfValid(device_, fallbackColorTexture2d_);
    releaseFluidTextureIfValid(device_, fallbackDepthTexture2d_);
    releaseFluidTextureIfValid(device_, fallbackTexture2dArray_);
    releaseFluidTextureIfValid(device_, fallbackTexture3d_);
    if (device_ != nullptr && nearestClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(device_, nearestClampSampler_);
    }
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    opaqueHdrPipeline_ = opaqueSdrPipeline_ = translucentHdrPipeline_ = translucentSdrPipeline_ =
        downsampleHdrPipeline_ = nullptr;
    linearClampSampler_ = nearestClampSampler_ = nullptr;
    fallbackTexturesInitialized_ = hasPendingFallbackInitialization_ = false;
    activeFrameIdentity_ = {};
    tileCache_.clear();
    requestedKeys_.clear();
    missingKeys_.clear();
    activeOpaqueTiles_.clear();
    activeTranslucentTiles_.clear();
    activeOpaqueDrawBatches_.clear();
    activeTranslucentDrawBatches_.clear();
    frameCounter_ = remainingUnbuiltTileCount_ = lastUploadedGeometryBytes_ = 0U;
    initialWarmupCompleted_ = deferredGpuUploadPending_ = false;
}

bool TileFluidRenderer::prepareAndUploadFrame(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const engine::surfaceExplorer::SurfaceChunk> visibleChunks,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief* relief,
    double radiusMeters, core::WorkQueue* workQueue, bool allowProgressiveStreaming, std::uint64_t landingGeneration,
    double uploadBudgetMilliseconds, std::span<const glm::ivec3> excludedOpaqueTileBounds) {
    activeOpaqueTiles_.clear();
    activeTranslucentTiles_.clear();
    activeOpaqueDrawBatches_.clear();
    activeTranslucentDrawBatches_.clear();
    remainingUnbuiltTileCount_ = lastUploadedGeometryBytes_ = 0U;
    deferredGpuUploadPending_ = false;
    if (device_ == nullptr || commandBuffer == nullptr || relief == nullptr || !relief->planetaryCells ||
        !relief->planetaryCells->grid || !(radiusMeters > 0.0) || visibleChunks.empty()) {
        return true;
    }
    const detail::FluidFallbackSamplersAndTextures fallbacks{
        linearClampSampler_,     nearestClampSampler_,   fallbackColorTexture2d_,
        fallbackDepthTexture2d_, fallbackTexture2dArray_, fallbackTexture3d_,
    };
    if (!detail::initializeFluidFallbackTexturesOnce(commandBuffer, fallbacks, fallbackTexturesInitialized_,
                                                     hasPendingFallbackInitialization_)) {
        return false;
    }

    ++frameCounter_;
    detail::synchronizeFluidFrameIdentity(explorer, *relief, radiusMeters, landingGeneration, activeFrameIdentity_,
                                          tileCache_, opaqueArena_, translucentArena_, initialWarmupCompleted_);
    detail::planAndBuildVisibleArchetypeFluidTiles(
        visibleChunks, activeFrameIdentity_, explorer, *relief, radiusMeters, workQueue, allowProgressiveStreaming,
        frameCounter_, initialWarmupCompleted_, tileCache_, requestedKeys_, missingKeys_, activeOpaqueTiles_,
        activeTranslucentTiles_, remainingUnbuiltTileCount_);

    if (!excludedOpaqueTileBounds.empty() && !activeOpaqueTiles_.empty()) {
        std::erase_if(activeOpaqueTiles_, [&](const std::shared_ptr<const CompiledArchetypeFluidTile>& tile) noexcept {
            if (!tile) {
                return true;
            }
            const glm::ivec3 bounds{tile->key.westMeters, tile->key.northMeters, tile->key.edgeMeters};
            return std::find(excludedOpaqueTileBounds.begin(), excludedOpaqueTileBounds.end(), bounds) !=
                   excludedOpaqueTileBounds.end();
        });
    }

    const double resolvedBudgetMilliseconds =
        allowProgressiveStreaming
            ? (uploadBudgetMilliseconds >= 0.0
                   ? std::min(uploadBudgetMilliseconds, world::maximumProgressiveSurfaceGpuUploadMilliseconds)
                   : world::maximumProgressiveSurfaceGpuUploadMilliseconds)
            : -1.0;
    const std::size_t byteBudget =
        allowProgressiveStreaming ? archetypeFluidMaximumProgressiveUploadBytesPerFrame : 0U;

    double elapsedUploadMilliseconds = 0.0;
    bool opaqueDeferred = false;
    if (!uploadArchetypeFluidTilesToArena(device_, commandBuffer, opaqueArena_, activeOpaqueTiles_, frameCounter_,
                                          byteBudget, resolvedBudgetMilliseconds, &opaqueDeferred,
                                          &elapsedUploadMilliseconds)) {
        return false;
    }
    const double remainingBudgetMilliseconds =
        resolvedBudgetMilliseconds >= 0.0 ? std::max(0.0, resolvedBudgetMilliseconds - elapsedUploadMilliseconds) : -1.0;
    const std::size_t remainingByteBudget =
        byteBudget > 0U
            ? (byteBudget > opaqueArena_.lastUploadedBytes ? (byteBudget - opaqueArena_.lastUploadedBytes) : 1U)
            : 0U;
    bool translucentDeferred = false;
    if (!uploadArchetypeFluidTilesToArena(device_, commandBuffer, translucentArena_, activeTranslucentTiles_,
                                          frameCounter_, remainingByteBudget, remainingBudgetMilliseconds,
                                          &translucentDeferred, &elapsedUploadMilliseconds)) {
        return false;
    }

    deferredGpuUploadPending_ = opaqueDeferred || translucentDeferred;
    lastUploadedGeometryBytes_ = opaqueArena_.lastUploadedBytes + translucentArena_.lastUploadedBytes;
    collectDrawableTileFluidBatches(opaqueArena_, activeOpaqueTiles_, activeOpaqueDrawBatches_);
    collectDrawableTileFluidBatches(translucentArena_, activeTranslucentTiles_, activeTranslucentDrawBatches_);
    return true;
}

void TileFluidRenderer::drawOpaque(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
    const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
    const world::CascadeShadowRenderer* cascadeShadowRenderer,
    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion, bool useLinearHdrPipeline) const noexcept {
    const detail::FluidFallbackSamplersAndTextures fallbacks{
        linearClampSampler_,     nearestClampSampler_,   fallbackColorTexture2d_,
        fallbackDepthTexture2d_, fallbackTexture2dArray_, fallbackTexture3d_,
    };
    detail::recordOpaqueFluidDrawPass(
        renderPass, commandBuffer, useLinearHdrPipeline ? opaqueHdrPipeline_ : opaqueSdrPipeline_, opaqueArena_,
        activeOpaqueDrawBatches_, fallbacks, surfaceUniforms, atmosphereLookupUniforms, magmaCrustUniforms,
        cascadeShadowUniforms, surfaceClipmap, volumetricCloudNoise, atmosphereLookupTextures, cascadeShadowRenderer,
        screenSpaceOcclusion);
}

bool TileFluidRenderer::drawTranslucentPass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTarget, SDL_GPUTextureFormat colorTargetFormat,
    SDL_GPUTexture* depthTarget, std::uint32_t depthWidthPixels, std::uint32_t depthHeightPixels,
    const world::SurfaceLightingClipmap& surfaceClipmap,
    const world::VolumetricCloudNoiseTextures& volumetricCloudNoise,
    const world::OceanWaveFieldTextures& oceanWaveFieldTextures,
    const world::AtmosphereLookupTextures& atmosphereLookupTextures,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const engine::surfaceExplorer::SurfaceExplorerView& explorerView, float nearPlaneMeters, float farPlaneMeters,
    bool useLinearHdrPipeline, const SDL_Rect* viewport) noexcept {
    if (!hasDrawableTranslucentFluidTiles()) {
        return true;
    }
    if (graphicsDevice_ == nullptr || device_ == nullptr || commandBuffer == nullptr || colorTarget == nullptr ||
        depthTarget == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        return false;
    }

    const SDL_GPUTextureFormat resolvedColorFormat =
        colorTargetFormat != SDL_GPU_TEXTUREFORMAT_INVALID
            ? colorTargetFormat
            : (useLinearHdrPipeline ? archetypeFluidHdrColorFormat : swapchainFormat_);
    SDL_GPUGraphicsPipeline* pipeline =
        (useLinearHdrPipeline && resolvedColorFormat == archetypeFluidHdrColorFormat)
            ? translucentHdrPipeline_
            : ((!useLinearHdrPipeline && resolvedColorFormat == swapchainFormat_)
                   ? translucentSdrPipeline_
                   : acquireTranslucentFluidPipeline(*graphicsDevice_, resolvedColorFormat));
    if (pipeline == nullptr) {
        return false;
    }

    const std::uint32_t halfWidthPixels = std::max(1U, (depthWidthPixels + 1U) / 2U);
    const std::uint32_t halfHeightPixels = std::max(1U, (depthHeightPixels + 1U) / 2U);
    SDL_GPUGraphicsPipeline* downsamplePipeline =
        resolvedColorFormat == archetypeFluidHdrColorFormat
            ? downsampleHdrPipeline_
            : acquireOpaqueSceneDownsamplePipeline(*graphicsDevice_, resolvedColorFormat);
    const bool copyOpaqueScene =
        useLinearHdrPipeline && depthWidthPixels > 0U && depthHeightPixels > 0U && downsamplePipeline != nullptr &&
        detail::ensureOpaqueSceneCopyTexturePair(device_, halfWidthPixels, halfHeightPixels, resolvedColorFormat,
                                                 opaqueSceneCopyTexture_, opaqueDepthCopyTexture_, copyColorFormat_,
                                                 copyWidthPixels_, copyHeightPixels_);
    if (copyOpaqueScene &&
        !downsampleOpaqueSceneForTranslucentFluid(commandBuffer, downsamplePipeline, colorTarget,
                                                  opaqueSceneCopyTexture_, depthTarget, opaqueDepthCopyTexture_,
                                                  linearClampSampler_, nearestClampSampler_)) {
        return false;
    }

    const detail::FluidFallbackSamplersAndTextures fallbacks{
        linearClampSampler_,     nearestClampSampler_,   fallbackColorTexture2d_,
        fallbackDepthTexture2d_, fallbackTexture2dArray_, fallbackTexture3d_,
    };
    return detail::recordTranslucentFluidDrawPass(
        commandBuffer, colorTarget, depthTarget, pipeline, translucentArena_, activeTranslucentDrawBatches_, fallbacks,
        opaqueSceneCopyTexture_, opaqueDepthCopyTexture_, copyOpaqueScene, depthWidthPixels, depthHeightPixels,
        surfaceClipmap, volumetricCloudNoise, oceanWaveFieldTextures, atmosphereLookupTextures, surfaceUniforms,
        explorerView, nearPlaneMeters, farPlaneMeters, useLinearHdrPipeline, viewport);
}

void TileFluidRenderer::finishSubmission(bool wasSubmitted) noexcept {
    finishTileFluidGpuArenaSubmission(opaqueArena_, wasSubmitted);
    finishTileFluidGpuArenaSubmission(translucentArena_, wasSubmitted);
    if (wasSubmitted && hasPendingFallbackInitialization_) {
        fallbackTexturesInitialized_ = true;
    }
    hasPendingFallbackInitialization_ = false;
}

} // namespace derivean::render::archetypeFluid
