#include "terrain-tile-manager/service/TerrainTileManager.hpp"

#include "archetype-fluid/fn/ArchetypeFluidDrawDispatch.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/BuildOceanWaveFieldFrameData.hpp"
#include "stratified-continuum/fn/EnsureNearFieldStratifiedTiles.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "terrain-tile-manager/fn/TerrainTileDrawDispatch.hpp"
#include "terrain-tile-manager/fn/TerrainTileGpuArenas.hpp"

namespace derivean::render::terrainTileManager {

TerrainTileManager::~TerrainTileManager() {
    release();
}

bool TerrainTileManager::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    swapchainFormat_ = graphicsDevice.swapchainFormat();
    if (device_ == nullptr || !pipelines_.initialize(graphicsDevice, device_, swapchainFormat_) ||
        !vertexWaveTextures_.initialize(device_)) {
        release();
        return false;
    }
    return true;
}

void TerrainTileManager::release() noexcept {
    sceneCopyState_.release(device_);
    vertexWaveTextures_.release();
    releaseTerrainTileGpuArenas(device_, gpuArenas_);
    pipelines_.release(device_);

    graphicsDevice_ = nullptr;
    device_ = nullptr;
    swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    activeFrameIdentity_ = {};
    previousRepresentationByBounds_.clear();
    tileCache_.clear();
    drawBatches_.clear();
    desiredCameraTiles_.clear();
    desiredShadowOnlyTiles_.clear();
    uploadCandidates_.clear();
    hotTileKeys_.clear();
    frameCounter_ = remainingUnbuiltTileCount_ = 0U;
    initialWarmupCompleted_ = hasPendingNearFieldStratifiedTiles_ = hasDeferredGpuUpload_ = false;
}

void TerrainTileManager::synchronizeFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                  const engine::surfaceExplorer::SurfaceRelief& relief,
                                                  double planetRadiusMeters, std::uint64_t landingGeneration) {
    const TerrainTileFrameIdentity nextIdentity =
        makeTerrainTileFrameIdentity(explorer, relief, planetRadiusMeters, landingGeneration);
    if (activeFrameIdentity_.initialized && nextIdentity == activeFrameIdentity_) {
        return;
    }
    const bool chartFrameChanged =
        !activeFrameIdentity_.initialized || !activeFrameIdentity_.matchesChartFrame(nextIdentity);
    if (chartFrameChanged) {
        tileCache_.clear();
        previousRepresentationByBounds_.clear();
        invalidateTerrainTileGpuArenas(gpuArenas_);
        initialWarmupCompleted_ = false;
    } else if (activeFrameIdentity_.chartIdentityHash != nextIdentity.chartIdentityHash) {
        previousRepresentationByBounds_.clear();
    }
    activeFrameIdentity_ = nextIdentity;
}

bool TerrainTileManager::prepareAndUploadFrame(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const glm::vec4> culledVisibleChunks,
    const engine::surfaceExplorer::SurfaceChunkStream& stream, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief* relief, double planetRadiusMeters, glm::dvec2 horizonRingCenterMeters,
    double horizonRingInnerHalfExtentMeters, bool horizonRingActive,
    const world::PlanetSurfaceUniforms& surfaceUniforms, core::WorkQueue* workQueue, bool allowProgressiveStreaming,
    std::uint64_t landingGeneration, double uploadBudgetMilliseconds, double* recordedUploadMillisecondsOut) {
    drawBatches_.clear();
    remainingUnbuiltTileCount_ = 0U;
    hasPendingNearFieldStratifiedTiles_ = hasDeferredGpuUpload_ = false;
    gpuArenas_.lastUploadedBytes = 0U;
    if (device_ == nullptr || commandBuffer == nullptr || !world::isVolumetricTerrainEligible(relief) ||
        !(planetRadiusMeters > 0.0)) {
        return true;
    }
    if (!archetypeFluid::detail::initializeFluidFallbackTexturesOnce(commandBuffer, pipelines_.fallbackView(),
                                                                     pipelines_.fallbackTexturesInitialized,
                                                                     pipelines_.hasPendingFallbackInitialization)) {
        return false;
    }

    ++frameCounter_;
    static_cast<void>(engine::stratifiedContinuum::ensureNearFieldStratifiedMatterVolumeTiles(
        relief, engine::surfaceExplorer::surfaceGroundDirection(explorer, planetRadiusMeters), planetRadiusMeters,
        workQueue, allowProgressiveStreaming ? 1U : 5U, &hasPendingNearFieldStratifiedTiles_));
    synchronizeFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);

    planAndCompileDesiredTerrainTiles(
        culledVisibleChunks, stream, explorer, *relief, planetRadiusMeters, horizonRingCenterMeters,
        horizonRingInnerHalfExtentMeters, horizonRingActive, activeFrameIdentity_, workQueue, allowProgressiveStreaming,
        frameCounter_, initialWarmupCompleted_, previousRepresentationByBounds_, tileCache_, gpuArenas_,
        desiredCameraTiles_, desiredShadowOnlyTiles_, uploadCandidates_, hotTileKeys_, remainingUnbuiltTileCount_);

    if (!uploadTerrainTilesToGpuArenas(device_, commandBuffer, gpuArenas_, uploadCandidates_, tileCache_, hotTileKeys_,
                                       frameCounter_, allowProgressiveStreaming, uploadBudgetMilliseconds,
                                       hasDeferredGpuUpload_, recordedUploadMillisecondsOut)) {
        finishSubmission(false);
        return false;
    }

    resolveActiveTerrainDrawBatches(desiredCameraTiles_, desiredShadowOnlyTiles_, surfaceUniforms, frameCounter_,
                                    gpuArenas_, drawBatches_);

    if (!drawBatches_.translucentFluidBatches.empty()) {
        const auto explorerView =
            engine::surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, relief);
        const world::OceanWaveFieldFrameData waveFieldData =
            world::buildOceanWaveFieldFrameData(explorer, explorerView, planetRadiusMeters, relief);
        if (!vertexWaveTextures_.ensureInitializedAndUpdated(commandBuffer, waveFieldData.snapshot)) {
            finishSubmission(false);
            return false;
        }
    }
    return true;
}

void TerrainTileManager::drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                       const world::PlanetSurfaceUniforms& passUniforms,
                                       world::SurfaceDepthPassMode depthPassMode) const noexcept {
    const bool isShadowCascade = depthPassMode == world::SurfaceDepthPassMode::ShadowCascade;
    detail::recordTerrainTileDepthDraws(
        renderPass, commandBuffer,
        isShadowCascade ? pipelines_.volumetricShadowDepthPipeline : pipelines_.volumetricPrepassDepthPipeline,
        isShadowCascade ? pipelines_.meshletShadowDepthPipeline : pipelines_.meshletPrepassDepthPipeline, gpuArenas_,
        drawBatches_, passUniforms, depthPassMode);
}

void TerrainTileManager::drawOpaque(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const world::AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const world::MagmaCrustShaderUniforms& magmaCrustUniforms,
    const world::CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const world::SurfaceLightingClipmap* surfaceClipmap,
    const world::VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const world::AtmosphereLookupTextures* atmosphereLookupTextures,
    const world::SurfaceDetailTextures* surfaceDetailTextures,
    const world::CascadeShadowRenderer* cascadeShadowRenderer,
    const world::ScreenSpaceAmbientOcclusion* screenSpaceOcclusion, bool useLinearHdrPipeline) const noexcept {
    detail::recordTerrainTileOpaqueDraws(
        renderPass, commandBuffer,
        useLinearHdrPipeline ? pipelines_.volumetricHdrPipeline : pipelines_.volumetricSdrPipeline,
        useLinearHdrPipeline ? pipelines_.meshletHdrPipeline : pipelines_.meshletSdrPipeline,
        useLinearHdrPipeline ? pipelines_.opaqueFluidHdrPipeline : pipelines_.opaqueFluidSdrPipeline, gpuArenas_,
        drawBatches_, pipelines_.fallbackView(), surfaceUniforms, atmosphereLookupUniforms, magmaCrustUniforms,
        cascadeShadowUniforms, surfaceClipmap, volumetricCloudNoise, atmosphereLookupTextures, surfaceDetailTextures,
        cascadeShadowRenderer, screenSpaceOcclusion);
}

bool TerrainTileManager::drawTranslucentFluidPass(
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
    return detail::recordTerrainTileTranslucentFluidPass(
        graphicsDevice_, device_, swapchainFormat_, pipelines_.translucentFluidHdrPipeline,
        pipelines_.translucentFluidSdrPipeline, pipelines_.downsampleHdrPipeline, gpuArenas_, drawBatches_,
        vertexWaveTextures_, pipelines_.fallbackView(), sceneCopyState_, commandBuffer, colorTarget, colorTargetFormat,
        depthTarget, depthWidthPixels, depthHeightPixels, surfaceClipmap, volumetricCloudNoise, oceanWaveFieldTextures,
        atmosphereLookupTextures, surfaceUniforms, explorerView, nearPlaneMeters, farPlaneMeters, useLinearHdrPipeline,
        viewport);
}

void TerrainTileManager::finishSubmission(bool wasSubmitted) noexcept {
    finishTerrainTileGpuArenaSubmission(gpuArenas_, wasSubmitted);
    vertexWaveTextures_.finishSubmission(wasSubmitted);
    pipelines_.fallbackTexturesInitialized =
        pipelines_.fallbackTexturesInitialized || (wasSubmitted && pipelines_.hasPendingFallbackInitialization);
    pipelines_.hasPendingFallbackInitialization = false;
}

} // namespace derivean::render::terrainTileManager
