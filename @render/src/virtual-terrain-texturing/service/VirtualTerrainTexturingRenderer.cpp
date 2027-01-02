// Cohesive RAII GPU service (585 lines): owns persistent 3584x2048 hardware BC7_RGBA_UNORM Sparse Virtual Terrain
// Texture atlases (448 x 128x128 border-padded pages, 14.00 MiB physical atlases / ~16.80 MiB total including 8-page
// RGBA8 scratch & staging ring, with automatic RGBA8_UNORM fallback), velocity-predictive toroidal clipmap epoch state,
// live surface mutation tracking, steady-frame zero-work reuse, and triple-buffered async BC7 download/upload
// streaming.
#include "virtual-terrain-texturing/service/VirtualTerrainTexturingRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "unified-memory/fn/UnifiedMemoryAlignmentHelpers.hpp"
#include "virtual-terrain-texturing/fn/AcquireVirtualTerrainTexturingPipelines.hpp"
#include "virtual-terrain-texturing/fn/DrainVirtualTerrainCompressedBatches.hpp"
#include "virtual-terrain-texturing/fn/RecordVirtualTerrainTexturingPasses.hpp"
#include "virtual-terrain-texturing/fn/VirtualTerrainTexturingResourceHelpers.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstring>

namespace derivean::render::virtualTerrainTexturing {

VirtualTerrainTexturingRenderer::~VirtualTerrainTexturingRenderer() {
    release();
}

bool VirtualTerrainTexturingRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    uploadRing_ = &graphicsDevice.unifiedMemoryUploadRing();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    if (device_ == nullptr || uploadRing_ == nullptr || linearClampSampler_ == nullptr) {
        release();
        return false;
    }
    pipelines_ = acquireVirtualTerrainTexturingPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void VirtualTerrainTexturingRenderer::release() noexcept {
    detail::releaseVirtualTerrainResources(device_, resources_);
    pipelines_ = {};
    device_ = nullptr;
    uploadRing_ = nullptr;
    linearClampSampler_ = nullptr;
    committedEpoch_ = {};
    stagedEpoch_ = {};
    currentUniforms_ = {};
    committedStateStorageUniforms_ = {};
    stagedStateStorageUniforms_ = {};
    telemetry_ = {};
    pendingRegionCount_ = 0U;
    stagedConsumedRegionCount_ = 0U;
    mutationCursor_ = {};
    nextTelemetrySlotIndex_ = 0U;
    readyUploadCount_ = 0U;
    stagedConsumedUploadCount_ = 0U;
    invalidationEpoch_ = 1U;
    stagedColdDrainSnapshot_ = {};
    committedViewProjection_ = glm::mat4{0.0f};
    committedObserverAnchor_ = glm::vec3{0.0f, 0.0f, 0.0f};
    committedViewportExtent_ = glm::uvec2{0U, 0U};
    committedViewportTargetAndOrigin_ = glm::uvec4{0U, 0U, 0U, 0U};
    committedClipmapMinimumPages_.fill(glm::ivec4{0, 0, 0, 0});
    stagedViewProjection_ = glm::mat4{0.0f};
    stagedObserverAnchor_ = glm::vec3{0.0f, 0.0f, 0.0f};
    stagedViewportExtent_ = glm::uvec2{0U, 0U};
    stagedViewportTargetAndOrigin_ = glm::uvec4{0U, 0U, 0U, 0U};
    stagedClipmapMinimumPages_.fill(glm::ivec4{0, 0, 0, 0});
    lastChangeFrameIndex_ = 0U;
    stagedChangeFrameIndex_ = 0U;
    lastHarvestedFrameIndex_ = 0U;
    lastHarvestedDirtyOrDeferredCount_ = 1U;
    hasCommittedPose_ = false;
    hasCommittedStateStorageUniforms_ = false;
    hasPendingStateStorageUpload_ = false;
    forceFullInvalidation_ = false;
    stagedFullInvalidation_ = false;
    stagedAllowProgressiveStreaming_ = true;
    stagedSkippedSteadyPasses_ = false;
    hasPendingSubmission_ = false;
    activeForCurrentFrame_ = false;
}

void VirtualTerrainTexturingRenderer::invalidateWorldRegion(const glm::vec3& centerAnchorMeters,
                                                            float radiusMeters) noexcept {
    if (radiusMeters <= 0.0f) {
        return;
    }
    ++telemetry_.regionalInvalidationCount;
    if (pendingRegionCount_ >= virtualTerrainMaximumInvalidationRegions) {
        forceFullInvalidation_ = true;
        pendingRegionCount_ = 0U;
        return;
    }
    pendingRegions_[pendingRegionCount_++] = VirtualTerrainInvalidationRegion{
        .centerAnchorMeters = centerAnchorMeters,
        .radiusMeters = radiusMeters,
    };
}

void VirtualTerrainTexturingRenderer::invalidateAllPages() noexcept {
    forceFullInvalidation_ = true;
    pendingRegionCount_ = 0U;
}

void VirtualTerrainTexturingRenderer::setForceUncompressedAtlas(bool forceUncompressed) noexcept {
    if (forceUncompressedAtlas_ == forceUncompressed) {
        return;
    }
    forceUncompressedAtlas_ = forceUncompressed;
    if (device_ != nullptr && resources_.isReady()) {
        SDL_WaitForGPUIdle(device_);
        flushPendingCompressedReadbacksSynchronously();
        detail::releaseVirtualTerrainResources(device_, resources_);
    }
    readyUploadCount_ = 0U;
    committedEpoch_ = {};
    hasCommittedPose_ = false;
    hasCommittedStateStorageUniforms_ = false;
    forceFullInvalidation_ = true;
    ++invalidationEpoch_;
}

bool VirtualTerrainTexturingRenderer::recordStandaloneBc7ScratchCompressionPass(
    SDL_GPUCommandBuffer* commandBuffer, std::uint32_t pageCount) const noexcept {
    if (commandBuffer == nullptr || !resources_.isReady() || !resources_.compressedAtlasEnabled ||
        pipelines_.compressDirtyPagesBc7Pipeline == nullptr || pageCount == 0U) {
        return false;
    }
    const std::uint32_t clampedPages = std::min(pageCount, virtualTerrainCompressedBatchPageCapacity);
    const SDL_GPUStorageBufferReadWriteBinding compressedWriteBinding =
        detail::makePersistentBufferBinding(resources_.compressedBlocksBuffer);
    SDL_GPUComputePass* compressPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &compressedWriteBinding, 1U);
    if (compressPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(compressPass, pipelines_.compressDirtyPagesBc7Pipeline);
    const std::array<SDL_GPUTexture*, 2U> scratchReadTextures{{
        resources_.scratchAlbedoRoughnessTexture,
        resources_.scratchNormalDetailTexture,
    }};
    SDL_BindGPUComputeStorageTextures(compressPass, 0U, scratchReadTextures.data(),
                                      static_cast<Uint32>(scratchReadTextures.size()));
    const std::uint32_t blockGroupsPerSide = virtualTerrainPageBlocksPerSide / virtualTerrainCompressThreadGroupSize;
    SDL_DispatchGPUCompute(compressPass, blockGroupsPerSide, blockGroupsPerSide, clampedPages * 2U);
    SDL_EndGPUComputePass(compressPass);
    return true;
}

bool VirtualTerrainTexturingRenderer::prepareAndRecordPasses(
    SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const world::SurfaceFrameIdentity& currentFrameIdentity,
    const engine::surfaceExplorer::SurfaceRelief* relief, SDL_GPUBuffer* visibilityDepthBuffer,
    SDL_GPUBuffer* resolvedSurfaceBuffer, const sparseSdf::SparseSignedDistanceRenderer& sparseSignedDistanceRenderer,
    const terrain::meso_evolution::LiveMesoSurfaceTilePoolBindings& liveMesoBindings,
    const proceduralPbrCache::ProceduralPbrTextureCache& proceduralPbrTextureCache, bool allowProgressiveStreaming,
    const engine::predictiveStreaming::PredictiveStreamingMotion& streamingMotion,
    SDL_GPUBuffer* externalDirtyPageWorkListBuffer) noexcept {
    activeForCurrentFrame_ = false;
    hasPendingSubmission_ = false;
    telemetry_.active = false;
    telemetry_.svtPassMilliseconds = 0.0;
    stagedColdDrainSnapshot_.valid = false;

    const bool requiredInputsReady = device_ != nullptr && commandBuffer != nullptr && pipelines_.isComplete() &&
                                     visibilityDepthBuffer != nullptr && resolvedSurfaceBuffer != nullptr &&
                                     sparseSignedDistanceRenderer.hasValidColumnContextClipmap() &&
                                     sparseSignedDistanceRenderer.stackRecipesBuffer() != nullptr &&
                                     sparseSignedDistanceRenderer.stratigraphyRecordsBuffer() != nullptr &&
                                     proceduralPbrTextureCache.isInitialized() &&
                                     proceduralPbrTextureCache.cacheUniforms().cacheStatusAndCounts.x != 0U &&
                                     proceduralPbrTextureCache.albedoHeightArrayTexture() != nullptr &&
                                     proceduralPbrTextureCache.normalRoughnessOcclusionArrayTexture() != nullptr &&
                                     proceduralPbrTextureCache.trilinearAnisotropicSampler() != nullptr &&
                                     liveMesoBindings.elevationDeltaMetersArray != nullptr &&
                                     liveMesoBindings.primaryPhysicalMasksArray != nullptr &&
                                     liveMesoBindings.secondaryPhysicalMasksArray != nullptr &&
                                     liveMesoBindings.tertiaryPhysicalMasksArray != nullptr;
    if (!requiredInputsReady) {
        currentUniforms_ = {};
        return true;
    }

    if (!allowProgressiveStreaming && resources_.compressedAtlasEnabled) {
        flushPendingCompressedReadbacksSynchronously();
    } else {
        pollCompletedReadbacks();
    }
    detail::synchronizeLiveSurfaceLedgerInvalidations(
        mutationCursor_, surfaceUniforms, relief,
        [this](const glm::vec3& centerAnchorMeters, float radiusMeters) noexcept {
            invalidateWorldRegion(centerAnchorMeters, radiusMeters);
        },
        [this]() noexcept {
            invalidateAllPages();
        });

    if (!detail::ensureVirtualTerrainResourcesAllocated(device_, resources_, forceUncompressedAtlas_,
                                                        externalDirtyPageWorkListBuffer)) {
        currentUniforms_ = {};
        return false;
    }
    refreshResourceTelemetryFields();

    const std::span<const VirtualTerrainInvalidationRegion> pendingSpan(pendingRegions_.data(), pendingRegionCount_);
    const std::uint32_t queuedUploadCount = resources_.compressedAtlasEnabled ? readyUploadCount_ : 0U;
    const VirtualTerrainUniformBuildResult buildResult = buildVirtualTerrainTexturingUniforms(
        committedEpoch_, surfaceUniforms, currentFrameIdentity, liveMesoBindings.uniforms,
        proceduralPbrTextureCache.effectiveBakeCount(), allowProgressiveStreaming, resources_.compressedAtlasEnabled,
        queuedUploadCount, forceFullInvalidation_, pendingSpan, streamingMotion);
    currentUniforms_ = buildResult.uniforms;

    const glm::vec3 currentObserverAnchor(surfaceUniforms.eyeMetersAndRadius);
    const glm::uvec2 currentViewportExtent{cameraFrameUniforms.viewportExtentAndReserved.x,
                                           cameraFrameUniforms.viewportExtentAndReserved.y};
    const glm::uvec4 currentViewportTargetAndOrigin = cameraFrameUniforms.targetAndViewportDimensions;
    const bool cameraPoseUnchanged = hasCommittedPose_ && committedViewProjection_ == surfaceUniforms.viewProjection &&
                                     committedObserverAnchor_ == currentObserverAnchor &&
                                     committedViewportExtent_ == currentViewportExtent &&
                                     committedViewportTargetAndOrigin_ == currentViewportTargetAndOrigin &&
                                     committedClipmapMinimumPages_ == currentUniforms_.clipmapMinimumPageAndReserved;
    const bool sceneOrCameraChanged = buildResult.triggeredFullInvalidation ||
                                      buildResult.consumedInvalidationRegionCount > 0U || !cameraPoseUnchanged;
    const bool hasPendingCompressedWork =
        resources_.compressedAtlasEnabled && (readyUploadCount_ > 0U || hasPendingCompressedReadbacks());
    const bool steadyWarmCacheReuse = committedEpoch_.initialized && !sceneOrCameraChanged &&
                                      !hasPendingCompressedWork && lastHarvestedFrameIndex_ >= lastChangeFrameIndex_ &&
                                      lastHarvestedDirtyOrDeferredCount_ == 0U;

    if (steadyWarmCacheReuse) {
        telemetry_.bakedDirtyPageCount = 0U;
        telemetry_.evictedPhysicalPages = 0U;
        telemetry_.pendingBudgetDeferredPages = 0U;
        telemetry_.cachedHitPageCount = telemetry_.requestedPageCount;
        telemetry_.pageCacheHitRate = 1.0;
        telemetry_.svtPassMilliseconds = 0.0;
        stagedEpoch_ = committedEpoch_;
        stagedFullInvalidation_ = false;
        stagedConsumedRegionCount_ = 0U;
        stagedConsumedUploadCount_ = 0U;
        stagedAllowProgressiveStreaming_ = allowProgressiveStreaming;
        stagedSkippedSteadyPasses_ = true;
        stagedViewProjection_ = committedViewProjection_;
        stagedObserverAnchor_ = committedObserverAnchor_;
        stagedViewportExtent_ = committedViewportExtent_;
        stagedViewportTargetAndOrigin_ = committedViewportTargetAndOrigin_;
        stagedClipmapMinimumPages_ = committedClipmapMinimumPages_;
        stagedChangeFrameIndex_ = lastChangeFrameIndex_;
        hasPendingSubmission_ = true;
        activeForCurrentFrame_ = true;
        telemetry_.active = true;
        return true;
    }

    const bool stateUniformsIdentical =
        hasCommittedStateStorageUniforms_ &&
        unifiedMemory::areGpuUniformWordsBitwiseIdentical(currentUniforms_, committedStateStorageUniforms_);
    const bool skipStateUpload =
        uploadRing_ != nullptr && uploadRing_->isUnifiedFastPathActive() && stateUniformsIdentical;
    stagedStateStorageUniforms_ = currentUniforms_;
    hasPendingStateStorageUpload_ = !skipStateUpload;

    const std::uint32_t uploadCountForThisFrame =
        (!buildResult.triggeredFullInvalidation && resources_.compressedAtlasEnabled) ? readyUploadCount_ : 0U;
    const std::span<const VirtualTerrainPendingCompressedPageDescriptor> uploadSpan(readyUploadDescriptors_.data(),
                                                                                    uploadCountForThisFrame);

    const auto started = std::chrono::steady_clock::now();
    const detail::VirtualTerrainBakeAndCompressInputs bakeAndCompressInputs{
        .pipelines = &pipelines_,
        .resources = &resources_,
        .surfaceUniforms = &surfaceUniforms,
        .sparseSdfGridUniforms = &sparseSignedDistanceRenderer.activeGridUniforms(),
        .proceduralPbrCacheUniforms = &proceduralPbrTextureCache.cacheUniforms(),
        .liveMesoBindings = liveMesoBindings,
        .columnContextClipmapBuffer = sparseSignedDistanceRenderer.columnContextClipmapBuffer(),
        .stackRecipesBuffer = sparseSignedDistanceRenderer.stackRecipesBuffer(),
        .stratigraphyRecordsBuffer = sparseSignedDistanceRenderer.stratigraphyRecordsBuffer(),
        .proceduralPbrAlbedoHeightArray = proceduralPbrTextureCache.albedoHeightArrayTexture(),
        .proceduralPbrNormalRoughnessOcclusionArray = proceduralPbrTextureCache.normalRoughnessOcclusionArrayTexture(),
        .proceduralPbrAnisotropicSampler = proceduralPbrTextureCache.trilinearAnisotropicSampler(),
        .linearClampSampler = linearClampSampler_,
    };
    const detail::VirtualTerrainPassRecordInputs passInputs{
        .device = device_,
        .uploadRing = uploadRing_,
        .commandBuffer = commandBuffer,
        .skipStateStorageBufferUpload = skipStateUpload,
        .virtualTerrainUniforms = &currentUniforms_,
        .cameraFrameUniforms = &cameraFrameUniforms,
        .visibilityDepthBuffer = visibilityDepthBuffer,
        .resolvedSurfaceBuffer = resolvedSurfaceBuffer,
        .bakeAndCompress = bakeAndCompressInputs,
        .pendingCompressedUploads = uploadSpan,
        .pendingCompressedBlocksBytes =
            resources_.compressedAtlasEnabled ? resources_.compressedCpuUploadStagingBytes.get() : nullptr,
    };
    if (!detail::recordVirtualTerrainTexturingGpuPasses(passInputs)) {
        currentUniforms_ = {};
        return false;
    }
    telemetry_.svtPassMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();

    if (!allowProgressiveStreaming && resources_.compressedAtlasEnabled) {
        stagedColdDrainSnapshot_ = StagedColdDrainSnapshot{
            .surfaceUniforms = surfaceUniforms,
            .sparseSdfGridUniforms = sparseSignedDistanceRenderer.activeGridUniforms(),
            .proceduralPbrCacheUniforms = proceduralPbrTextureCache.cacheUniforms(),
            .liveMesoBindings = liveMesoBindings,
            .columnContextClipmapBuffer = sparseSignedDistanceRenderer.columnContextClipmapBuffer(),
            .stackRecipesBuffer = sparseSignedDistanceRenderer.stackRecipesBuffer(),
            .stratigraphyRecordsBuffer = sparseSignedDistanceRenderer.stratigraphyRecordsBuffer(),
            .proceduralPbrAlbedoHeightArray = proceduralPbrTextureCache.albedoHeightArrayTexture(),
            .proceduralPbrNormalRoughnessOcclusionArray =
                proceduralPbrTextureCache.normalRoughnessOcclusionArrayTexture(),
            .proceduralPbrAnisotropicSampler = proceduralPbrTextureCache.trilinearAnisotropicSampler(),
            .valid = true,
        };
    }

    stagedEpoch_ = buildResult.nextEpochState;
    stagedFullInvalidation_ = buildResult.triggeredFullInvalidation;
    stagedConsumedRegionCount_ = buildResult.consumedInvalidationRegionCount;
    stagedConsumedUploadCount_ = uploadCountForThisFrame;
    stagedAllowProgressiveStreaming_ = allowProgressiveStreaming;
    stagedSkippedSteadyPasses_ = false;
    stagedViewProjection_ = surfaceUniforms.viewProjection;
    stagedObserverAnchor_ = currentObserverAnchor;
    stagedViewportExtent_ = currentViewportExtent;
    stagedViewportTargetAndOrigin_ = currentViewportTargetAndOrigin;
    stagedClipmapMinimumPages_ = currentUniforms_.clipmapMinimumPageAndReserved;
    stagedChangeFrameIndex_ = sceneOrCameraChanged ? buildResult.nextEpochState.frameCounter : lastChangeFrameIndex_;
    hasPendingSubmission_ = true;
    activeForCurrentFrame_ = true;
    telemetry_.active = true;
    return true;
}

void VirtualTerrainTexturingRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingSubmission_) {
        if (hasPendingStateStorageUpload_) {
            committedStateStorageUniforms_ = stagedStateStorageUniforms_;
            hasCommittedStateStorageUniforms_ = true;
        }
        if (!stagedSkippedSteadyPasses_) {
            committedEpoch_ = stagedEpoch_;
            committedViewProjection_ = stagedViewProjection_;
            committedObserverAnchor_ = stagedObserverAnchor_;
            committedViewportExtent_ = stagedViewportExtent_;
            committedViewportTargetAndOrigin_ = stagedViewportTargetAndOrigin_;
            committedClipmapMinimumPages_ = stagedClipmapMinimumPages_;
            lastChangeFrameIndex_ = stagedChangeFrameIndex_;
            hasCommittedPose_ = true;
            if (stagedFullInvalidation_) {
                ++telemetry_.fullInvalidationCount;
                ++invalidationEpoch_;
                forceFullInvalidation_ = false;
                pendingRegionCount_ = 0U;
                readyUploadCount_ = 0U;
            } else {
                if (stagedConsumedRegionCount_ > 0U) {
                    const std::uint32_t removeCount = std::min(stagedConsumedRegionCount_, pendingRegionCount_);
                    const std::uint32_t remainingCount = pendingRegionCount_ - removeCount;
                    for (std::uint32_t index = 0U; index < remainingCount; ++index) {
                        pendingRegions_[index] = pendingRegions_[index + removeCount];
                    }
                    pendingRegionCount_ = remainingCount;
                }
                if (stagedConsumedUploadCount_ > 0U) {
                    telemetry_.compressedPageUploadCount += stagedConsumedUploadCount_;
                    readyUploadCount_ = 0U;
                }
            }

            if (!stagedAllowProgressiveStreaming_ && resources_.compressedAtlasEnabled &&
                stagedColdDrainSnapshot_.valid) {
                flushPendingCompressedReadbacksSynchronously();
                const detail::VirtualTerrainBakeAndCompressInputs drainInputs{
                    .pipelines = &pipelines_,
                    .resources = &resources_,
                    .surfaceUniforms = &stagedColdDrainSnapshot_.surfaceUniforms,
                    .sparseSdfGridUniforms = &stagedColdDrainSnapshot_.sparseSdfGridUniforms,
                    .proceduralPbrCacheUniforms = &stagedColdDrainSnapshot_.proceduralPbrCacheUniforms,
                    .liveMesoBindings = stagedColdDrainSnapshot_.liveMesoBindings,
                    .columnContextClipmapBuffer = stagedColdDrainSnapshot_.columnContextClipmapBuffer,
                    .stackRecipesBuffer = stagedColdDrainSnapshot_.stackRecipesBuffer,
                    .stratigraphyRecordsBuffer = stagedColdDrainSnapshot_.stratigraphyRecordsBuffer,
                    .proceduralPbrAlbedoHeightArray = stagedColdDrainSnapshot_.proceduralPbrAlbedoHeightArray,
                    .proceduralPbrNormalRoughnessOcclusionArray =
                        stagedColdDrainSnapshot_.proceduralPbrNormalRoughnessOcclusionArray,
                    .proceduralPbrAnisotropicSampler = stagedColdDrainSnapshot_.proceduralPbrAnisotropicSampler,
                    .linearClampSampler = linearClampSampler_,
                };
                const detail::VirtualTerrainColdDrainSummary summary = detail::drainColdCompressedBatchesSynchronously(
                    device_, pipelines_, resources_, currentUniforms_, drainInputs);
                if (summary.succeeded) {
                    std::array<std::uint32_t, virtualTerrainCounterWordCount> aggregatedWords{};
                    aggregatedWords[0U] = summary.requestedPageCount;
                    aggregatedWords[1U] = summary.cachedHitPageCount;
                    aggregatedWords[2U] = summary.bakedDirtyPageCount;
                    aggregatedWords[3U] = summary.allocatedPhysicalPages;
                    aggregatedWords[4U] = summary.evictedPhysicalPages;
                    aggregatedWords[5U] = summary.pendingBudgetDeferredPages;
                    aggregatedWords[6U] = summary.frameIndex;
                    applyCounterWords(aggregatedWords);
                    // Cold drain already uploaded and committed every drained page to Resident.
                    lastHarvestedDirtyOrDeferredCount_ = summary.pendingBudgetDeferredPages;
                    telemetry_.compressedPageUploadCount += summary.uploadedPageCount;
                }
            } else {
                enqueueTelemetryReadback();
            }
        }
    } else if (!wasSubmitted) {
        if (hasPendingStateStorageUpload_) {
            hasCommittedStateStorageUniforms_ = false;
        }
        activeForCurrentFrame_ = false;
        telemetry_.active = false;
    }
    stagedColdDrainSnapshot_.valid = false;
    hasPendingStateStorageUpload_ = false;
    hasPendingSubmission_ = false;
    stagedFullInvalidation_ = false;
    stagedSkippedSteadyPasses_ = false;
    stagedConsumedRegionCount_ = 0U;
    stagedConsumedUploadCount_ = 0U;
    pollCompletedReadbacks();
}

bool VirtualTerrainTexturingRenderer::hasPendingCompressedReadbacks() const noexcept {
    for (const VirtualTerrainTelemetrySlot& slot : resources_.telemetrySlots) {
        if (slot.pendingHarvest && slot.includesCompressedBatch) {
            return true;
        }
    }
    return false;
}

void VirtualTerrainTexturingRenderer::refreshResourceTelemetryFields() noexcept {
    telemetry_.compressedAtlasEnabled = resources_.compressedAtlasEnabled;
    telemetry_.physicalAtlasBytes = resources_.physicalAtlasGpuBytes;
    telemetry_.totalAllocatedGpuBytes = resources_.allocatedGpuBytes;
}

void VirtualTerrainTexturingRenderer::applyCounterWords(
    const std::array<std::uint32_t, virtualTerrainCounterWordCount>& words) noexcept {
    telemetry_.requestedPageCount = words[0U];
    telemetry_.cachedHitPageCount = words[1U];
    telemetry_.bakedDirtyPageCount = words[2U];
    telemetry_.allocatedPhysicalPages = words[3U];
    telemetry_.evictedPhysicalPages = words[4U];
    telemetry_.pendingBudgetDeferredPages = words[5U];
    lastHarvestedFrameIndex_ = words[6U];
    lastHarvestedDirtyOrDeferredCount_ = words[2U] + words[5U];
    telemetry_.pageCacheHitRate =
        (telemetry_.requestedPageCount > 0U)
            ? (static_cast<double>(telemetry_.cachedHitPageCount) / static_cast<double>(telemetry_.requestedPageCount))
            : 1.0;
    refreshResourceTelemetryFields();
}

void VirtualTerrainTexturingRenderer::harvestTelemetrySlot(VirtualTerrainTelemetrySlot& slot) noexcept {
    if (device_ == nullptr || slot.downloadTransferBuffer == nullptr) {
        return;
    }
    if (const auto* mappedBytes =
            static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(device_, slot.downloadTransferBuffer, false));
        mappedBytes != nullptr) {
        std::array<std::uint32_t, virtualTerrainCounterWordCount> counterWords{};
        std::memcpy(counterWords.data(), mappedBytes + virtualTerrainDownloadCountersByteOffset, sizeof(counterWords));
        if (slot.includesCompressedBatch && resources_.compressedAtlasEnabled &&
            slot.invalidationEpoch == invalidationEpoch_) {
            const std::uint32_t batchCount = std::min(counterWords[2U], virtualTerrainCompressedBatchPageCapacity);
            const std::uint32_t frameIndex = counterWords[6U];
            if (batchCount > 0U && readyUploadCount_ + batchCount <= virtualTerrainMaximumCompressedUploadCommits) {
                for (std::uint32_t pageIndex = 0U; pageIndex < batchCount; ++pageIndex) {
                    const std::uint32_t packedTileAndSlot =
                        counterWords[virtualTerrainCompressedJobMetadataWordOffset + pageIndex];
                    const std::uint32_t physicalPageIndex = packedTileAndSlot & 0xFFFFU;
                    const std::uint32_t virtualSlotIndex = packedTileAndSlot >> 16U;
                    readyUploadDescriptors_[readyUploadCount_ + pageIndex] =
                        VirtualTerrainPendingCompressedPageDescriptor{
                            .physicalTileColumn = physicalPageIndex % virtualTerrainPhysicalAtlasColumns,
                            .physicalTileRow = physicalPageIndex / virtualTerrainPhysicalAtlasColumns,
                            .virtualSlotIndex = virtualSlotIndex,
                            .jobFrameIndex = frameIndex,
                    };
                }
                const std::size_t destinationOffset = static_cast<std::size_t>(readyUploadCount_) * 2ULL *
                                                      static_cast<std::size_t>(virtualTerrainCompressedPageBytes);
                const std::size_t payloadBytes = static_cast<std::size_t>(batchCount) * 2ULL *
                                                 static_cast<std::size_t>(virtualTerrainCompressedPageBytes);
                std::memcpy(resources_.compressedCpuUploadStagingBytes.get() + destinationOffset,
                            mappedBytes + virtualTerrainDownloadBlocksByteOffset, payloadBytes);
                readyUploadCount_ += batchCount;
            }
        }
        SDL_UnmapGPUTransferBuffer(device_, slot.downloadTransferBuffer);
        if (slot.invalidationEpoch == invalidationEpoch_) {
            applyCounterWords(counterWords);
        }
    }
    if (slot.completionFence != nullptr) {
        SDL_ReleaseGPUFence(device_, slot.completionFence);
        slot.completionFence = nullptr;
    }
    slot.pendingHarvest = false;
}

void VirtualTerrainTexturingRenderer::pollCompletedReadbacks() noexcept {
    if (device_ == nullptr || !resources_.isReady()) {
        return;
    }
    for (VirtualTerrainTelemetrySlot& slot : resources_.telemetrySlots) {
        if (slot.pendingHarvest && slot.completionFence != nullptr &&
            SDL_QueryGPUFence(device_, slot.completionFence)) {
            harvestTelemetrySlot(slot);
        }
    }
}

void VirtualTerrainTexturingRenderer::flushPendingCompressedReadbacksSynchronously() noexcept {
    if (device_ == nullptr || !resources_.isReady()) {
        return;
    }
    for (VirtualTerrainTelemetrySlot& slot : resources_.telemetrySlots) {
        if (slot.pendingHarvest && slot.completionFence != nullptr) {
            SDL_WaitForGPUFences(device_, true, &slot.completionFence, 1U);
            harvestTelemetrySlot(slot);
        }
    }
}

void VirtualTerrainTexturingRenderer::enqueueTelemetryReadback() noexcept {
    if (device_ == nullptr || !resources_.isReady()) {
        return;
    }
    VirtualTerrainTelemetrySlot& slot = resources_.telemetrySlots[nextTelemetrySlotIndex_];
    if (slot.pendingHarvest) {
        if (slot.completionFence != nullptr && SDL_QueryGPUFence(device_, slot.completionFence)) {
            harvestTelemetrySlot(slot);
        } else if (resources_.compressedAtlasEnabled && slot.completionFence != nullptr) {
            // Never drop an in-flight compressed batch whose physical slots hold PendingUpload guards.
            SDL_WaitForGPUFences(device_, true, &slot.completionFence, 1U);
            harvestTelemetrySlot(slot);
        } else {
            return;
        }
    }
    SDL_GPUCommandBuffer* downloadCommands = SDL_AcquireGPUCommandBuffer(device_);
    if (downloadCommands == nullptr) {
        return;
    }
    if (!detail::recordBatchDownloadCopyPass(downloadCommands, resources_, slot.downloadTransferBuffer,
                                             resources_.compressedAtlasEnabled)) {
        SDL_CancelGPUCommandBuffer(downloadCommands);
        return;
    }
    slot.completionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(downloadCommands);
    slot.invalidationEpoch = invalidationEpoch_;
    slot.submittedFrameIndex = committedEpoch_.frameCounter;
    slot.includesCompressedBatch = resources_.compressedAtlasEnabled;
    slot.pendingHarvest = (slot.completionFence != nullptr);
    if (slot.pendingHarvest) {
        nextTelemetrySlotIndex_ = (nextTelemetrySlotIndex_ + 1U) % virtualTerrainTelemetryRingSlotCount;
    }
}

VirtualTerrainTexturingTelemetry VirtualTerrainTexturingRenderer::readbackTelemetrySynchronously() noexcept {
    if (device_ == nullptr || !resources_.isReady()) {
        return telemetry_;
    }
    flushPendingCompressedReadbacksSynchronously();
    return telemetry_;
}

} // namespace derivean::render::virtualTerrainTexturing
