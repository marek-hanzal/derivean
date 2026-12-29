#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/AcquireThreeBandTerrainPipelines.hpp"
#include "three-band-terrain/fn/InternalThreeBandLiveOverlayOverlap.hpp"

#include <array>
#include <chrono>
#include <cstddef>
#include <span>
#include <utility>

namespace derivean::render::world {

BreaklineMeshletRenderer::~BreaklineMeshletRenderer() {
    release();
}

bool BreaklineMeshletRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    const SDL_GPUTextureFormat swapchainFormat = graphicsDevice.swapchainFormat();
    hdrOpaquePipeline_ = acquireBreaklineMeshletOpaquePipeline(graphicsDevice, hdrSceneTextureFormat);
    sdrOpaquePipeline_ = acquireBreaklineMeshletOpaquePipeline(graphicsDevice, swapchainFormat);
    shadowDepthPipeline_ = acquireBreaklineMeshletDepthPipeline(graphicsDevice, SurfaceDepthPassMode::ShadowCascade);
    prepassDepthPipeline_ =
        acquireBreaklineMeshletDepthPipeline(graphicsDevice, SurfaceDepthPassMode::CameraDepthPrepass);
    if (hdrOpaquePipeline_ == nullptr || sdrOpaquePipeline_ == nullptr || shadowDepthPipeline_ == nullptr ||
        prepassDepthPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void BreaklineMeshletRenderer::release() noexcept {
    const std::array<SDL_GPUBuffer**, 3U> gpuBuffers{{&vertexStorageBuffer_, &indexBuffer_, &shellBlocksStorageBuffer_}};
    detail::releaseThreeBandGpuBuffers(device_, gpuBuffers, uploadTransferBuffer_);
    vertexCapacityBytes_ = indexCapacityBytes_ = shellBlockCapacityBytes_ = uploadTransferCapacityBytes_ = 0U;
    hdrOpaquePipeline_ = sdrOpaquePipeline_ = shadowDepthPipeline_ = prepassDepthPipeline_ = nullptr;
    device_ = nullptr;
    tileCache_.clear();
    plannedChunks_.clear();
    missingKeys_.clear();
    activeKeySequence_.clear();
    activeTiles_.clear();
    lastExcludedLowerBandIndex_.clear();
    stagedVertices_.clear();
    stagedIndices_.clear();
    stagedShellBlocks_.clear();
    clearCommittedDrawState();
    clearPendingDrawState();
    activeFrameIdentity_ = {};
    initialWarmupCompleted_ = deferredGpuUploadPending_ = gpuUploadDirty_ = awaitingFullSameChartRebuild_ = false;
    frameCounter_ = remainingUnbuiltTileCount_ = lastUploadedGeometryBytes_ = 0U;
}

void BreaklineMeshletRenderer::synchronizeFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                        const engine::surfaceExplorer::SurfaceRelief& relief,
                                                        double planetRadiusMeters, std::uint64_t landingGeneration) {
    const ThreeBandFrameIdentity nextIdentity =
        makeThreeBandFrameIdentity(explorer, relief, planetRadiusMeters, landingGeneration);
    if (activeFrameIdentity_.initialized && nextIdentity == activeFrameIdentity_) {
        return;
    }
    if (activeFrameIdentity_.initialized && activeFrameIdentity_.matchesBasePlanetaryIdentity(nextIdentity)) {
        const bool erasedAnyTile = detail::eraseBandBTilesOverlappingChangedLiveOverlay(
            tileCache_, activeFrameIdentity_, nextIdentity, explorer, relief, planetRadiusMeters);
        activeFrameIdentity_ = nextIdentity;
        if (erasedAnyTile) {
            gpuUploadDirty_ = true;
            coveredKeysMatchLastUpload_ = false;
        }
        return;
    }
    const bool sameChartFrame = activeFrameIdentity_.initialized && activeFrameIdentity_.matchesSameChartFrame(nextIdentity);
    tileCache_.clear();
    initialWarmupCompleted_ = false;
    activeFrameIdentity_ = nextIdentity;
    gpuUploadDirty_ = true;
    coveredKeysMatchLastUpload_ = false;
    if (sameChartFrame) {
        awaitingFullSameChartRebuild_ = true;
        return;
    }
    awaitingFullSameChartRebuild_ = false;
    clearPendingDrawState();
    clearCommittedDrawState();
}

bool BreaklineMeshletRenderer::prepareAndUploadFrame(SDL_GPUCommandBuffer* commandBuffer,
                                                     std::span<const glm::vec4> candidateBandBChunks,
                                                     const CoveredThreeBandStaticChunkSet& excludedLowerBandKeys,
                                                     const CoveredThreeBandStaticChunkSet& excludedUpperBandKeys,
                                                     const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                     const engine::surfaceExplorer::SurfaceRelief* relief,
                                                     double planetRadiusMeters, core::WorkQueue* workQueue,
                                                     bool allowProgressiveStreaming, std::uint64_t landingGeneration,
                                                     double gpuUploadBudgetMilliseconds,
                                                     double* recordedUploadMillisecondsOut) {
    clearPendingDrawState();
    remainingUnbuiltTileCount_ = lastUploadedGeometryBytes_ = 0U;
    activeFrameDrawsCommitted_ = deferredGpuUploadPending_ = false;
    lastExcludedLowerBandIndex_.rebuild(excludedLowerBandKeys);
    const auto clearActiveCoverage = [&]() noexcept {
        coveredStaticChunkKeys_.clear();
        coveredKeysMatchLastUpload_ = false;
    };
    if (device_ == nullptr || commandBuffer == nullptr || !isVolumetricTerrainEligible(relief) ||
        candidateBandBChunks.empty()) {
        clearActiveCoverage();
        return true;
    }

    ++frameCounter_;
    synchronizeFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);
    planVisibleBandBMeshletChunks(candidateBandBChunks, excludedLowerBandKeys, excludedUpperBandKeys,
                                  explorer.chartMeters, plannedChunks_);
    detail::collectActiveBandBTilesWithResidentFallback(plannedChunks_, tileCache_, lastExcludedLowerBandIndex_,
                                                        excludedUpperBandKeys, frameCounter_, activeKeySequence_,
                                                        activeTiles_, &missingKeys_);
    if (!missingKeys_.empty()) {
        detail::buildMissingBandBTileCacheEntries(missingKeys_, explorer, *relief, planetRadiusMeters, workQueue,
                                                  allowProgressiveStreaming, initialWarmupCompleted_, frameCounter_,
                                                  tileCache_, remainingUnbuiltTileCount_);
        detail::collectActiveBandBTilesWithResidentFallback(plannedChunks_, tileCache_, lastExcludedLowerBandIndex_,
                                                            excludedUpperBandKeys, frameCounter_, activeKeySequence_,
                                                            activeTiles_, nullptr);
    }
    if (remainingUnbuiltTileCount_ == 0U) {
        initialWarmupCompleted_ = true;
        awaitingFullSameChartRebuild_ = false;
    }

    const bool hasCommittedGpuDraws = !committedDrawBatches_.empty() && vertexStorageBuffer_ != nullptr &&
                                      indexBuffer_ != nullptr && shellBlocksStorageBuffer_ != nullptr;
    const auto reuseCommittedDraws = [&]() {
        detail::populateFilteredBandBCoveredStaticChunkKeys(lastUploadedKeySequence_, lastExcludedLowerBandIndex_,
                                                            excludedUpperBandKeys, coveredStaticChunkKeys_);
        activeFrameDrawsCommitted_ = true;
        coveredKeysMatchLastUpload_ = false;
    };
    if (awaitingFullSameChartRebuild_ && remainingUnbuiltTileCount_ > 0U && allowProgressiveStreaming &&
        hasCommittedGpuDraws) {
        reuseCommittedDraws();
        return true;
    }
    if (activeTiles_.empty()) {
        clearActiveCoverage();
        return true;
    }
    if (!gpuUploadDirty_ && hasCommittedGpuDraws &&
        (activeKeySequence_ == lastUploadedKeySequence_ ||
         detail::canReuseCommittedBandBUploadWithLowerBandMask(activeKeySequence_, lastUploadedKeySequence_,
                                                               lastExcludedLowerBandIndex_))) {
        const bool exactMatch = activeKeySequence_ == lastUploadedKeySequence_;
        if (!exactMatch || !coveredKeysMatchLastUpload_) {
            detail::populateFilteredBandBCoveredStaticChunkKeys(activeKeySequence_, lastExcludedLowerBandIndex_,
                                                                excludedUpperBandKeys, coveredStaticChunkKeys_);
            coveredKeysMatchLastUpload_ = exactMatch;
        }
        activeFrameDrawsCommitted_ = true;
        return true;
    }
    if (allowProgressiveStreaming && gpuUploadBudgetMilliseconds >= 0.0 && gpuUploadBudgetMilliseconds <= 0.0) {
        deferredGpuUploadPending_ = true;
        hasCommittedGpuDraws ? reuseCommittedDraws() : clearActiveCoverage();
        return true;
    }

    detail::populateFilteredBandBCoveredStaticChunkKeys(activeKeySequence_, lastExcludedLowerBandIndex_,
                                                        excludedUpperBandKeys, coveredStaticChunkKeys_);
    coveredKeysMatchLastUpload_ = false;
    pendingBufferMutation_ = true;
    const auto uploadStarted = std::chrono::steady_clock::now();
    if (!detail::stageAndUploadActiveBandBTiles(
            device_, commandBuffer, activeTiles_, stagedVertices_, stagedIndices_, stagedShellBlocks_,
            pendingDrawBatches_, pendingTriangleCount_, pendingShellBlockCount_, lastUploadedGeometryBytes_,
            vertexStorageBuffer_, vertexCapacityBytes_, indexBuffer_, indexCapacityBytes_, shellBlocksStorageBuffer_,
            shellBlockCapacityBytes_, uploadTransferBuffer_, uploadTransferCapacityBytes_)) {
        coveredStaticChunkKeys_.clear();
        return false;
    }
    if (recordedUploadMillisecondsOut != nullptr) {
        *recordedUploadMillisecondsOut +=
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - uploadStarted).count();
    }
    pendingUploadedKeySequence_.assign(activeKeySequence_.begin(), activeKeySequence_.end());
    hasPendingUpload_ = true;
    return true;
}

void BreaklineMeshletRenderer::drawDepthOnly(SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer,
                                             const PlanetSurfaceUniforms& passUniforms,
                                             SurfaceDepthPassMode depthPassMode) const noexcept {
    const auto batches = activeDrawBatches();
    SDL_GPUGraphicsPipeline* pipeline =
        depthPassMode == SurfaceDepthPassMode::ShadowCascade ? shadowDepthPipeline_ : prepassDepthPipeline_;
    if (pipeline == nullptr || batches.empty() || vertexStorageBuffer_ == nullptr || indexBuffer_ == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    detail::issueBreaklineMeshletIndexedDraws(renderPass, commandBuffer, vertexStorageBuffer_, indexBuffer_,
                                              passUniforms, batches, &lastExcludedLowerBandIndex_);
}

void BreaklineMeshletRenderer::drawOpaque(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfaceUniforms& surfaceUniforms,
    const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const MagmaCrustShaderUniforms& magmaCrustUniforms, const CascadeShadowShaderUniforms& cascadeShadowUniforms,
    const SurfaceLightingClipmap* surfaceClipmap, const VolumetricCloudNoiseTextures* volumetricCloudNoise,
    const AtmosphereLookupTextures* atmosphereLookupTextures, const CascadeShadowRenderer* cascadeShadowRenderer,
    const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion, bool useLinearHdrPipeline) const noexcept {
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrOpaquePipeline_ : sdrOpaquePipeline_;
    detail::issueBreaklineMeshletOpaqueDraw(
        renderPass, commandBuffer, pipeline, vertexStorageBuffer_, indexBuffer_, shellBlocksStorageBuffer_,
        activeDrawBatches(), surfaceUniforms, atmosphereLookupUniforms, magmaCrustUniforms, cascadeShadowUniforms,
        surfaceClipmap, volumetricCloudNoise, atmosphereLookupTextures, cascadeShadowRenderer, screenSpaceOcclusion,
        &lastExcludedLowerBandIndex_);
}

void BreaklineMeshletRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingUpload_) {
        lastUploadedKeySequence_ = std::move(pendingUploadedKeySequence_);
        committedDrawBatches_ = std::move(pendingDrawBatches_);
        committedTriangleCount_ = pendingTriangleCount_;
        committedShellBlockCount_ = pendingShellBlockCount_;
        activeFrameDrawsCommitted_ = true;
        coveredKeysMatchLastUpload_ = true;
        gpuUploadDirty_ = false;
    } else if (!wasSubmitted && pendingBufferMutation_) {
        clearCommittedDrawState();
    }
    clearPendingDrawState();
}

} // namespace derivean::render::world
