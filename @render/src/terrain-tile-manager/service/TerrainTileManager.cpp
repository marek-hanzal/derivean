#include "terrain-tile-manager/service/TerrainTileManager.hpp"

#include "archetype-fluid/fn/ArchetypeFluidDrawDispatch.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface/fn/BuildOceanWaveFieldFrameData.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/schema/SurfaceTerrainCacheRevision.hpp"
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
        !vertexWaveTextures_.initialize(device_) || !archetypeInstanceRenderer_.initialize(graphicsDevice)) {
        release();
        return false;
    }
    return true;
}

void TerrainTileManager::release() noexcept {
    sceneCopyState_.release(device_);
    vertexWaveTextures_.release();
    archetypeInstanceRenderer_.release();
    releaseTerrainTileGpuArenas(device_, gpuArenas_);
    pipelines_.release(device_);

    graphicsDevice_ = nullptr;
    device_ = nullptr;
    swapchainFormat_ = SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    activeFrameIdentity_ = {};
    quadtreeHysteresisState_.clear();
    tileCache_.clear();
    drawBatches_.clear();
    desiredCameraTiles_.clear();
    desiredShadowOnlyTiles_.clear();
    uploadCandidates_.clear();
    hotBounds_.clear();
    frameCounter_ = remainingUnbuiltTileCount_ = 0U;
    lastTileBakeMilliseconds_ = 0.0;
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
        quadtreeHysteresisState_.clear();
        invalidateTerrainTileGpuArenas(gpuArenas_);
        initialWarmupCompleted_ = false;
    }
    activeFrameIdentity_ = nextIdentity;
}

bool TerrainTileManager::prepareAndUploadFrame(
    SDL_GPUCommandBuffer* commandBuffer, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief* relief, double planetRadiusMeters,
    const world::PlanetSurfaceUniforms& surfaceUniforms,
    const simulation::columnHydrosphere::OceanWaveGpuFieldSnapshot* oceanWaveFieldSnapshot, core::WorkQueue* workQueue,
    bool allowProgressiveStreaming, std::uint64_t landingGeneration, double uploadBudgetMilliseconds,
    double* recordedUploadMillisecondsOut) {
    drawBatches_.clear();
    remainingUnbuiltTileCount_ = 0U;
    lastTileBakeMilliseconds_ = 0.0;
    hasPendingNearFieldStratifiedTiles_ = hasDeferredGpuUpload_ = false;
    gpuArenas_.lastUploadedBytes = 0U;
    if (device_ == nullptr || commandBuffer == nullptr ||
        !engine::surfaceExplorer::isPlanetarySurfaceTerrainEligible(relief) || !(planetRadiusMeters > 0.0)) {
        return true;
    }
    if (!archetypeFluid::detail::initializeFluidFallbackTexturesOnce(commandBuffer, pipelines_.fallbackView(),
                                                                     pipelines_.fallbackTexturesInitialized,
                                                                     pipelines_.hasPendingFallbackInitialization)) {
        return false;
    }

    ++frameCounter_;
    synchronizeFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);

    planAndCompileDesiredTerrainTiles(explorer, *relief, planetRadiusMeters, surfaceUniforms, activeFrameIdentity_,
                                      workQueue, allowProgressiveStreaming, frameCounter_, initialWarmupCompleted_,
                                      quadtreeHysteresisState_, tileCache_, gpuArenas_, desiredCameraTiles_,
                                      desiredShadowOnlyTiles_, uploadCandidates_, hotBounds_,
                                      remainingUnbuiltTileCount_, lastTileBakeMilliseconds_);

    if (!uploadTerrainTilesToGpuArenas(device_, commandBuffer, gpuArenas_, uploadCandidates_, hotBounds_, frameCounter_,
                                       allowProgressiveStreaming, uploadBudgetMilliseconds, hasDeferredGpuUpload_,
                                       recordedUploadMillisecondsOut)) {
        finishSubmission(false);
        return false;
    }

    resolveActiveTerrainDrawBatches(desiredCameraTiles_, desiredShadowOnlyTiles_, explorer, surfaceUniforms,
                                    frameCounter_, gpuArenas_, drawBatches_);

    if (!archetypeInstanceRenderer_.uploadFrameTileInstances(
            commandBuffer, drawBatches_.cameraArchetypeInstanceTiles, drawBatches_.shadowOnlyArchetypeInstanceTiles,
            drawBatches_.observerChartMeters, drawBatches_.observerAltitudeMeters)) {
        finishSubmission(false);
        return false;
    }
    drawBatches_.activeTriangleCount += archetypeInstanceRenderer_.activeTriangleCount();
    drawBatches_.activeDrawCallCount += archetypeInstanceRenderer_.activeDrawCallCount();

    if (!drawBatches_.translucentFluidBatches.empty()) {
        const auto resolveSnapshot = [&]() {
            if (oceanWaveFieldSnapshot != nullptr) {
                return *oceanWaveFieldSnapshot;
            }
            const auto explorerView =
                engine::surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, relief);
            return world::buildOceanWaveFieldFrameData(explorer, explorerView, planetRadiusMeters, relief).snapshot;
        };
        if (!vertexWaveTextures_.ensureInitializedAndUpdated(commandBuffer, resolveSnapshot())) {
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
    detail::recordTerrainTileDepthDraws(renderPass, commandBuffer,
                                        isShadowCascade ? pipelines_.cdlodShadowDepthPipeline
                                                        : pipelines_.cdlodPrepassDepthPipeline,
                                        gpuArenas_, drawBatches_, passUniforms, depthPassMode);
    archetypeInstanceRenderer_.drawDepthOnly(renderPass, commandBuffer, passUniforms, depthPassMode);
}

void TerrainTileManager::collectVisibilityDraws(std::vector<visibilityBuffer::VisibilityDrawRecord>& drawRecordsInOut,
                                                visibilityBuffer::VisibilityChannelBindings& channelBindingsInOut,
                                                TerrainTileVisibilityDrawOffsets& drawOffsetsOut) const {
    detail::collectTerrainTileVisibilityDraws(gpuArenas_, drawBatches_, drawRecordsInOut, channelBindingsInOut,
                                              drawOffsetsOut);
    drawOffsetsOut.archetypeInstanceFirstDrawIdentifier =
        archetypeInstanceRenderer_.collectVisibilityDraws(drawRecordsInOut, channelBindingsInOut);
}

void TerrainTileManager::drawVisibility(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                        const world::PlanetSurfaceUniforms& surfaceUniforms,
                                        const visibilityBuffer::VisibilityBufferPipelineSet& visibilityPipelines,
                                        const TerrainTileVisibilityDrawOffsets& drawOffsets,
                                        float bandACutoutRadiusMeters) const noexcept {
    detail::recordTerrainTileVisibilityDraws(renderPass, commandBuffer, visibilityPipelines, gpuArenas_, drawBatches_,
                                             surfaceUniforms, drawOffsets, bandACutoutRadiusMeters);
    archetypeInstanceRenderer_.drawVisibility(renderPass, commandBuffer, surfaceUniforms,
                                              visibilityPipelines.archetypeInstanceSolidVisibilityPipeline,
                                              visibilityPipelines.archetypeInstanceDoubleSidedVisibilityPipeline,
                                              drawOffsets.archetypeInstanceFirstDrawIdentifier);
}

bool TerrainTileManager::drawTranslucentFluidPass(const TerrainTileTranslucentPassInputs& passInputs) noexcept {
    if (!hasDrawableTranslucentFluidTiles()) {
        return true;
    }
    return detail::recordTerrainTileTranslucentFluidPass(
        graphicsDevice_, device_, swapchainFormat_, pipelines_.translucentFluidHdrPipeline,
        pipelines_.translucentFluidSdrPipeline, pipelines_.downsampleHdrPipeline, gpuArenas_, drawBatches_,
        vertexWaveTextures_, pipelines_.fallbackView(), sceneCopyState_, passInputs);
}

void TerrainTileManager::finishSubmission(bool wasSubmitted) noexcept {
    finishTerrainTileGpuArenaSubmission(gpuArenas_, wasSubmitted);
    if (wasSubmitted && !gpuArenas_.newlyCommittedBounds.empty()) {
        for (const TerrainTileBoundsKey& committedBounds : gpuArenas_.newlyCommittedBounds) {
            if (const auto iterator = tileCache_.find(committedBounds);
                iterator != tileCache_.end() && iterator->second.tile) {
                iterator->second.tile->releaseUploadedCpuGeometry();
            }
        }
        gpuArenas_.newlyCommittedBounds.clear();
    }
    vertexWaveTextures_.finishSubmission(wasSubmitted);
    archetypeInstanceRenderer_.finishSubmission(wasSubmitted);
    pipelines_.fallbackTexturesInitialized =
        pipelines_.fallbackTexturesInitialized || (wasSubmitted && pipelines_.hasPendingFallbackInitialization);
    pipelines_.hasPendingFallbackInitialization = false;
}

} // namespace derivean::render::terrainTileManager
