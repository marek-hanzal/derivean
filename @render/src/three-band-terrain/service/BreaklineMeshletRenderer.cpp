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
    lastUploadedKeySequence_.clear();
    pendingUploadedKeySequence_.clear();
    coveredStaticChunkKeys_.clear();
    committedDrawBatches_.clear();
    pendingDrawBatches_.clear();
    stagedVertices_.clear();
    stagedIndices_.clear();
    stagedShellBlocks_.clear();
    activeFrameIdentity_ = {};
    hasPendingUpload_ = pendingBufferMutation_ = activeFrameDrawsCommitted_ = initialWarmupCompleted_ =
        coveredKeysMatchLastUpload_ = deferredGpuUploadPending_ = false;
    frameCounter_ = remainingUnbuiltTileCount_ = committedTriangleCount_ = committedShellBlockCount_ = 0U;
    pendingTriangleCount_ = pendingShellBlockCount_ = lastUploadedGeometryBytes_ = 0U;
}

void BreaklineMeshletRenderer::synchronizeFrameIdentity(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                        const engine::surfaceExplorer::SurfaceRelief& relief,
                                                        double planetRadiusMeters, std::uint64_t landingGeneration) {
    const ThreeBandFrameIdentity nextIdentity =
        makeThreeBandFrameIdentity(explorer, relief, planetRadiusMeters, landingGeneration);
    if (activeFrameIdentity_.initialized && nextIdentity == activeFrameIdentity_) {
        return;
    }
    const bool onlyLiveOverlayChanged =
        activeFrameIdentity_.initialized && activeFrameIdentity_.matchesBasePlanetaryIdentity(nextIdentity);
    if (onlyLiveOverlayChanged) {
        const bool erasedAnyTile = detail::eraseBandBTilesOverlappingChangedLiveOverlay(
            tileCache_, activeFrameIdentity_, nextIdentity, explorer, relief, planetRadiusMeters);
        activeFrameIdentity_ = nextIdentity;
        if (!erasedAnyTile) {
            return;
        }
    } else {
        tileCache_.clear();
        initialWarmupCompleted_ = false;
        activeFrameIdentity_ = nextIdentity;
    }
    lastUploadedKeySequence_.clear();
    pendingUploadedKeySequence_.clear();
    committedDrawBatches_.clear();
    pendingDrawBatches_.clear();
    coveredStaticChunkKeys_.clear();
    coveredKeysMatchLastUpload_ = false;
    committedTriangleCount_ = committedShellBlockCount_ = pendingTriangleCount_ = pendingShellBlockCount_ = 0U;
    activeFrameDrawsCommitted_ = false;
}

bool BreaklineMeshletRenderer::prepareAndUploadFrame(SDL_GPUCommandBuffer* commandBuffer,
                                                     std::span<const glm::vec4> candidateStaticChunks,
                                                     std::span<const SurfaceChunkCacheKey> staticFallbackAncestors,
                                                     const CoveredThreeBandStaticChunkSet& excludedLowerBandKeys,
                                                     const CoveredThreeBandStaticChunkSet& excludedUpperBandKeys,
                                                     glm::dvec2 horizonRingCenterMeters, bool horizonRingActive,
                                                     const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                     const engine::surfaceExplorer::SurfaceRelief* relief,
                                                     double planetRadiusMeters, core::WorkQueue* workQueue,
                                                     bool allowProgressiveStreaming, std::uint64_t landingGeneration,
                                                     double gpuUploadBudgetMilliseconds,
                                                     double* recordedUploadMillisecondsOut) {
    pendingDrawBatches_.clear();
    pendingUploadedKeySequence_.clear();
    remainingUnbuiltTileCount_ = pendingTriangleCount_ = pendingShellBlockCount_ = lastUploadedGeometryBytes_ = 0U;
    hasPendingUpload_ = pendingBufferMutation_ = activeFrameDrawsCommitted_ = deferredGpuUploadPending_ = false;
    if (device_ == nullptr || commandBuffer == nullptr || !isVolumetricTerrainEligible(relief) ||
        candidateStaticChunks.empty()) {
        coveredStaticChunkKeys_.clear();
        coveredKeysMatchLastUpload_ = false;
        return true;
    }

    ++frameCounter_;
    synchronizeFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);
    planVisibleBandBMeshletChunks(candidateStaticChunks, staticFallbackAncestors, excludedLowerBandKeys,
                                  excludedUpperBandKeys, explorer.chartMeters, horizonRingCenterMeters,
                                  horizonRingActive, plannedChunks_);

    detail::collectActiveBandBTilesFromCache(plannedChunks_, tileCache_, frameCounter_, activeKeySequence_,
                                             activeTiles_, &missingKeys_);
    if (!missingKeys_.empty()) {
        detail::buildMissingBandBTileCacheEntries(missingKeys_, explorer, *relief, planetRadiusMeters, workQueue,
                                                  allowProgressiveStreaming, initialWarmupCompleted_, frameCounter_,
                                                  tileCache_, remainingUnbuiltTileCount_);
        detail::collectActiveBandBTilesFromCache(plannedChunks_, tileCache_, frameCounter_, activeKeySequence_,
                                                 activeTiles_, nullptr);
    } else {
        initialWarmupCompleted_ = true;
    }

    if (activeTiles_.empty()) {
        coveredStaticChunkKeys_.clear();
        coveredKeysMatchLastUpload_ = false;
        return true;
    }
    const bool hasCommittedGpuDraws = !committedDrawBatches_.empty() && vertexStorageBuffer_ != nullptr &&
                                      indexBuffer_ != nullptr && shellBlocksStorageBuffer_ != nullptr;
    if (activeKeySequence_ == lastUploadedKeySequence_ && hasCommittedGpuDraws) {
        if (!coveredKeysMatchLastUpload_) {
            detail::populateBandBCoveredStaticChunkKeys(activeKeySequence_, coveredStaticChunkKeys_);
            coveredKeysMatchLastUpload_ = true;
        }
        activeFrameDrawsCommitted_ = true;
        return true;
    }

    if (allowProgressiveStreaming && gpuUploadBudgetMilliseconds >= 0.0 && gpuUploadBudgetMilliseconds <= 0.0) {
        deferredGpuUploadPending_ = true;
        if (hasCommittedGpuDraws) {
            detail::populateBandBCoveredStaticChunkKeys(lastUploadedKeySequence_, coveredStaticChunkKeys_);
            activeFrameDrawsCommitted_ = coveredKeysMatchLastUpload_ = true;
        } else {
            coveredStaticChunkKeys_.clear();
            coveredKeysMatchLastUpload_ = false;
        }
        return true;
    }

    detail::populateBandBCoveredStaticChunkKeys(activeKeySequence_, coveredStaticChunkKeys_);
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
    if (batches.empty() || vertexStorageBuffer_ == nullptr || indexBuffer_ == nullptr) {
        return;
    }
    SDL_GPUGraphicsPipeline* pipeline =
        depthPassMode == SurfaceDepthPassMode::ShadowCascade ? shadowDepthPipeline_ : prepassDepthPipeline_;
    if (pipeline == nullptr) {
        return;
    }
    SDL_BindGPUGraphicsPipeline(renderPass, pipeline);
    detail::issueBreaklineMeshletIndexedDraws(renderPass, commandBuffer, vertexStorageBuffer_, indexBuffer_,
                                              passUniforms, batches);
}

void BreaklineMeshletRenderer::drawOpaque(
    SDL_GPURenderPass* renderPass, SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfaceUniforms& surfaceUniforms,
    const AtmosphereLookupSamplingUniforms* atmosphereLookupUniforms,
    const CascadeShadowShaderUniforms& cascadeShadowUniforms, const SurfaceLightingClipmap* surfaceClipmap,
    const VolumetricCloudNoiseTextures* volumetricCloudNoise, const AtmosphereLookupTextures* atmosphereLookupTextures,
    const CascadeShadowRenderer* cascadeShadowRenderer, const ScreenSpaceAmbientOcclusion* screenSpaceOcclusion,
    bool useLinearHdrPipeline) const noexcept {
    SDL_GPUGraphicsPipeline* pipeline = useLinearHdrPipeline ? hdrOpaquePipeline_ : sdrOpaquePipeline_;
    detail::issueBreaklineMeshletOpaqueDraw(
        renderPass, commandBuffer, pipeline, vertexStorageBuffer_, indexBuffer_, shellBlocksStorageBuffer_,
        activeDrawBatches(), surfaceUniforms, atmosphereLookupUniforms, cascadeShadowUniforms, surfaceClipmap,
        volumetricCloudNoise, atmosphereLookupTextures, cascadeShadowRenderer, screenSpaceOcclusion);
}

void BreaklineMeshletRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingUpload_) {
        lastUploadedKeySequence_ = std::move(pendingUploadedKeySequence_);
        committedDrawBatches_ = std::move(pendingDrawBatches_);
        committedTriangleCount_ = pendingTriangleCount_;
        committedShellBlockCount_ = pendingShellBlockCount_;
        activeFrameDrawsCommitted_ = true;
        coveredKeysMatchLastUpload_ = true;
    } else if (!wasSubmitted && pendingBufferMutation_) {
        lastUploadedKeySequence_.clear();
        committedDrawBatches_.clear();
        coveredStaticChunkKeys_.clear();
        coveredKeysMatchLastUpload_ = false;
        committedTriangleCount_ = committedShellBlockCount_ = 0U;
        activeFrameDrawsCommitted_ = false;
    }
    pendingUploadedKeySequence_.clear();
    pendingDrawBatches_.clear();
    pendingTriangleCount_ = pendingShellBlockCount_ = 0U;
    hasPendingUpload_ = pendingBufferMutation_ = false;
}

} // namespace derivean::render::world
