#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "hdr-bloom/constant/HdrBloomSettings.hpp"
#include "surface-volumetric-terrain/fn/PlanVisibleVolumetricChunks.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/AcquireThreeBandTerrainPipelines.hpp"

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
    if (device_ != nullptr) {
        if (vertexStorageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, vertexStorageBuffer_);
        }
        if (indexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, indexBuffer_);
        }
        if (shellBlocksStorageBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(device_, shellBlocksStorageBuffer_);
        }
    }
    vertexStorageBuffer_ = indexBuffer_ = shellBlocksStorageBuffer_ = nullptr;
    vertexCapacityBytes_ = indexCapacityBytes_ = shellBlockCapacityBytes_ = 0U;
    hdrOpaquePipeline_ = sdrOpaquePipeline_ = shadowDepthPipeline_ = prepassDepthPipeline_ = nullptr;
    device_ = nullptr;
    tileCache_.clear();
    plannedChunks_.clear();
    lastUploadedKeySequence_.clear();
    pendingUploadedKeySequence_.clear();
    coveredStaticChunkKeys_.clear();
    committedDrawBatches_.clear();
    pendingDrawBatches_.clear();
    stagedVertices_.clear();
    stagedIndices_.clear();
    stagedShellBlocks_.clear();
    activeFrameIdentity_ = {};
    hasPendingUpload_ = pendingBufferMutation_ = activeFrameDrawsCommitted_ = initialWarmupCompleted_ = false;
    frameCounter_ = 0U;
    remainingUnbuiltTileCount_ = committedTriangleCount_ = committedShellBlockCount_ = 0U;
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
    tileCache_.clear();
    if (!onlyLiveOverlayChanged) {
        initialWarmupCompleted_ = false;
    }
    lastUploadedKeySequence_.clear();
    pendingUploadedKeySequence_.clear();
    committedDrawBatches_.clear();
    pendingDrawBatches_.clear();
    coveredStaticChunkKeys_.clear();
    committedTriangleCount_ = committedShellBlockCount_ = pendingTriangleCount_ = pendingShellBlockCount_ = 0U;
    activeFrameDrawsCommitted_ = false;
    activeFrameIdentity_ = nextIdentity;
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
                                                     bool allowProgressiveStreaming, std::uint64_t landingGeneration) {
    coveredStaticChunkKeys_.clear();
    pendingDrawBatches_.clear();
    pendingUploadedKeySequence_.clear();
    remainingUnbuiltTileCount_ = pendingTriangleCount_ = pendingShellBlockCount_ = lastUploadedGeometryBytes_ = 0U;
    hasPendingUpload_ = pendingBufferMutation_ = activeFrameDrawsCommitted_ = false;
    if (device_ == nullptr || commandBuffer == nullptr || !isVolumetricTerrainEligible(relief) ||
        candidateStaticChunks.empty()) {
        return true;
    }

    ++frameCounter_;
    synchronizeFrameIdentity(explorer, *relief, planetRadiusMeters, landingGeneration);
    planVisibleBandBMeshletChunks(candidateStaticChunks, staticFallbackAncestors, excludedLowerBandKeys,
                                  excludedUpperBandKeys, explorer.chartMeters, horizonRingCenterMeters,
                                  horizonRingActive, plannedChunks_);

    std::vector<BandBMeshletTileKey> missingKeys;
    for (const PlannedBandBMeshletChunk& planned : plannedChunks_) {
        if (const auto iterator = tileCache_.find(planned.key); iterator != tileCache_.end()) {
            iterator->second.lastUsedFrame = frameCounter_;
        } else {
            missingKeys.push_back(planned.key);
        }
    }
    if (!missingKeys.empty()) {
        detail::buildMissingBandBTileCacheEntries(missingKeys, explorer, *relief, planetRadiusMeters, workQueue,
                                                  allowProgressiveStreaming, initialWarmupCompleted_, frameCounter_,
                                                  tileCache_, remainingUnbuiltTileCount_);
    } else {
        initialWarmupCompleted_ = true;
    }

    std::vector<BandBMeshletTileKey> activeKeySequence;
    std::vector<std::shared_ptr<const CompiledBandBMeshletTile>> activeTiles;
    activeKeySequence.reserve(plannedChunks_.size());
    activeTiles.reserve(plannedChunks_.size());
    for (const PlannedBandBMeshletChunk& planned : plannedChunks_) {
        const auto iterator = tileCache_.find(planned.key);
        if (iterator == tileCache_.end() || !iterator->second.tile || !iterator->second.tile->valid ||
            !iterator->second.tile->eligibleForBandB) {
            continue;
        }
        activeKeySequence.push_back(planned.key);
        activeTiles.push_back(iterator->second.tile);
        coveredStaticChunkKeys_.insert(planned.key.boundsKey);
    }

    if (activeTiles.empty()) {
        return true;
    }
    if (activeKeySequence == lastUploadedKeySequence_ && !committedDrawBatches_.empty() &&
        vertexStorageBuffer_ != nullptr && indexBuffer_ != nullptr && shellBlocksStorageBuffer_ != nullptr) {
        activeFrameDrawsCommitted_ = true;
        return true;
    }

    pendingBufferMutation_ = true;
    if (!detail::stageAndUploadActiveBandBTiles(
            device_, commandBuffer, activeTiles, stagedVertices_, stagedIndices_, stagedShellBlocks_,
            pendingDrawBatches_, pendingTriangleCount_, pendingShellBlockCount_, lastUploadedGeometryBytes_,
            vertexStorageBuffer_, vertexCapacityBytes_, indexBuffer_, indexCapacityBytes_, shellBlocksStorageBuffer_,
            shellBlockCapacityBytes_)) {
        coveredStaticChunkKeys_.clear();
        return false;
    }
    pendingUploadedKeySequence_ = std::move(activeKeySequence);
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
    } else if (!wasSubmitted && pendingBufferMutation_) {
        lastUploadedKeySequence_.clear();
        committedDrawBatches_.clear();
        coveredStaticChunkKeys_.clear();
        committedTriangleCount_ = committedShellBlockCount_ = 0U;
        activeFrameDrawsCommitted_ = false;
    }
    pendingUploadedKeySequence_.clear();
    pendingDrawBatches_.clear();
    pendingTriangleCount_ = pendingShellBlockCount_ = 0U;
    hasPendingUpload_ = pendingBufferMutation_ = false;
}

} // namespace derivean::render::world
