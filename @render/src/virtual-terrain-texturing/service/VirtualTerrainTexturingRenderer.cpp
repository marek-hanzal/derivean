// Cohesive RAII GPU service (394 lines): owns persistent 3584x2048 RGBA8_UNORM Sparse Virtual Terrain Texture atlases
// (448 x 128x128 border-padded pages, 56.05 MiB <= 64 MiB), toroidal clipmap epoch state, live surface mutation
// tracking, steady-frame zero-work warm reuse, and triple-buffered async DMA telemetry readback.
#include "virtual-terrain-texturing/service/VirtualTerrainTexturingRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "unified-memory/fn/UnifiedMemoryAlignmentHelpers.hpp"
#include "virtual-terrain-texturing/fn/AcquireVirtualTerrainTexturingPipelines.hpp"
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

    pollCompletedReadbacks();
    detail::synchronizeLiveSurfaceLedgerInvalidations(
        mutationCursor_, surfaceUniforms, relief,
        [this](const glm::vec3& centerAnchorMeters, float radiusMeters) noexcept {
            invalidateWorldRegion(centerAnchorMeters, radiusMeters);
        },
        [this]() noexcept {
            invalidateAllPages();
        });

    const std::span<const VirtualTerrainInvalidationRegion> pendingSpan(pendingRegions_.data(), pendingRegionCount_);
    const VirtualTerrainUniformBuildResult buildResult = buildVirtualTerrainTexturingUniforms(
        committedEpoch_, surfaceUniforms, currentFrameIdentity, liveMesoBindings.uniforms,
        proceduralPbrTextureCache.totalBakeCount(), allowProgressiveStreaming, forceFullInvalidation_, pendingSpan,
        streamingMotion);
    currentUniforms_ = buildResult.uniforms;
    if (!detail::ensureVirtualTerrainResourcesAllocated(device_, resources_, externalDirtyPageWorkListBuffer)) {
        currentUniforms_ = {};
        return false;
    }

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
    const bool steadyWarmCacheReuse = committedEpoch_.initialized && !sceneOrCameraChanged &&
                                      lastHarvestedFrameIndex_ >= lastChangeFrameIndex_ &&
                                      lastHarvestedDirtyOrDeferredCount_ == 0U;

    if (steadyWarmCacheReuse) {
        // Static converged frame: stateStorageBuffer, virtualPageTableBuffer, and both physical atlases already hold
        // every visible terrain page at 100% cache hit rate, avoiding redundant copy/compute passes and CPU encoding.
        telemetry_.bakedDirtyPageCount = 0U;
        telemetry_.evictedPhysicalPages = 0U;
        telemetry_.pendingBudgetDeferredPages = 0U;
        telemetry_.cachedHitPageCount = telemetry_.requestedPageCount;
        telemetry_.pageCacheHitRate = 1.0;
        telemetry_.svtPassMilliseconds = 0.0;
        stagedEpoch_ = committedEpoch_;
        stagedFullInvalidation_ = false;
        stagedConsumedRegionCount_ = 0U;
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

    const auto started = std::chrono::steady_clock::now();
    const detail::VirtualTerrainPassRecordInputs passInputs{
        .device = device_,
        .uploadRing = uploadRing_,
        .commandBuffer = commandBuffer,
        .skipStateStorageBufferUpload = skipStateUpload,
        .pipelines = &pipelines_,
        .resources = &resources_,
        .virtualTerrainUniforms = &currentUniforms_,
        .cameraFrameUniforms = &cameraFrameUniforms,
        .surfaceUniforms = &surfaceUniforms,
        .sparseSdfGridUniforms = &sparseSignedDistanceRenderer.activeGridUniforms(),
        .proceduralPbrCacheUniforms = &proceduralPbrTextureCache.cacheUniforms(),
        .liveMesoBindings = liveMesoBindings,
        .visibilityDepthBuffer = visibilityDepthBuffer,
        .resolvedSurfaceBuffer = resolvedSurfaceBuffer,
        .columnContextClipmapBuffer = sparseSignedDistanceRenderer.columnContextClipmapBuffer(),
        .stackRecipesBuffer = sparseSignedDistanceRenderer.stackRecipesBuffer(),
        .stratigraphyRecordsBuffer = sparseSignedDistanceRenderer.stratigraphyRecordsBuffer(),
        .proceduralPbrAlbedoHeightArray = proceduralPbrTextureCache.albedoHeightArrayTexture(),
        .proceduralPbrNormalRoughnessOcclusionArray = proceduralPbrTextureCache.normalRoughnessOcclusionArrayTexture(),
        .proceduralPbrAnisotropicSampler = proceduralPbrTextureCache.trilinearAnisotropicSampler(),
        .linearClampSampler = linearClampSampler_,
    };
    if (!detail::recordVirtualTerrainTexturingGpuPasses(passInputs)) {
        currentUniforms_ = {};
        return false;
    }
    telemetry_.svtPassMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();

    stagedEpoch_ = buildResult.nextEpochState;
    stagedFullInvalidation_ = buildResult.triggeredFullInvalidation;
    stagedConsumedRegionCount_ = buildResult.consumedInvalidationRegionCount;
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
                forceFullInvalidation_ = false;
                pendingRegionCount_ = 0U;
            } else if (stagedConsumedRegionCount_ > 0U) {
                const std::uint32_t removeCount = std::min(stagedConsumedRegionCount_, pendingRegionCount_);
                const std::uint32_t remainingCount = pendingRegionCount_ - removeCount;
                for (std::uint32_t index = 0U; index < remainingCount; ++index) {
                    pendingRegions_[index] = pendingRegions_[index + removeCount];
                }
                pendingRegionCount_ = remainingCount;
            }
            enqueueTelemetryReadback();
        }
    } else if (!wasSubmitted) {
        if (hasPendingStateStorageUpload_) {
            hasCommittedStateStorageUniforms_ = false;
        }
        activeForCurrentFrame_ = false;
        telemetry_.active = false;
    }
    hasPendingStateStorageUpload_ = false;
    hasPendingSubmission_ = false;
    stagedFullInvalidation_ = false;
    stagedSkippedSteadyPasses_ = false;
    stagedConsumedRegionCount_ = 0U;
    pollCompletedReadbacks();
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
}

void VirtualTerrainTexturingRenderer::harvestTelemetrySlot(VirtualTerrainTelemetrySlot& slot) noexcept {
    if (device_ == nullptr || slot.downloadTransferBuffer == nullptr) {
        return;
    }
    if (const void* mappedPointer = SDL_MapGPUTransferBuffer(device_, slot.downloadTransferBuffer, false);
        mappedPointer != nullptr) {
        std::array<std::uint32_t, virtualTerrainCounterWordCount> counterWords{};
        std::memcpy(counterWords.data(), mappedPointer, sizeof(counterWords));
        SDL_UnmapGPUTransferBuffer(device_, slot.downloadTransferBuffer);
        applyCounterWords(counterWords);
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

void VirtualTerrainTexturingRenderer::enqueueTelemetryReadback() noexcept {
    if (device_ == nullptr || !resources_.isReady()) {
        return;
    }
    VirtualTerrainTelemetrySlot& slot = resources_.telemetrySlots[nextTelemetrySlotIndex_];
    if (slot.pendingHarvest) {
        if (slot.completionFence != nullptr && SDL_QueryGPUFence(device_, slot.completionFence)) {
            harvestTelemetrySlot(slot);
        } else {
            return;
        }
    }
    SDL_GPUCommandBuffer* downloadCommands = SDL_AcquireGPUCommandBuffer(device_);
    if (downloadCommands == nullptr) {
        return;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(downloadCommands);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(downloadCommands);
        return;
    }
    const SDL_GPUBufferRegion sourceRegion{
        .buffer = resources_.indirectDispatchAndCountersBuffer,
        .offset = 0U,
        .size = virtualTerrainCounterWordCount * sizeof(std::uint32_t),
    };
    const SDL_GPUTransferBufferLocation destinationLocation{
        .transfer_buffer = slot.downloadTransferBuffer,
        .offset = 0U,
    };
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);
    slot.completionFence = SDL_SubmitGPUCommandBufferAndAcquireFence(downloadCommands);
    slot.pendingHarvest = (slot.completionFence != nullptr);
    if (slot.pendingHarvest) {
        nextTelemetrySlotIndex_ = (nextTelemetrySlotIndex_ + 1U) % virtualTerrainTelemetryRingSlotCount;
    }
}

VirtualTerrainTexturingTelemetry VirtualTerrainTexturingRenderer::readbackTelemetrySynchronously() noexcept {
    if (device_ == nullptr || !resources_.isReady()) {
        return telemetry_;
    }
    for (VirtualTerrainTelemetrySlot& slot : resources_.telemetrySlots) {
        if (slot.pendingHarvest && slot.completionFence != nullptr) {
            SDL_WaitForGPUFences(device_, true, &slot.completionFence, 1U);
            harvestTelemetrySlot(slot);
        }
    }
    return telemetry_;
}

} // namespace derivean::render::virtualTerrainTexturing
