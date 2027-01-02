// Cohesive RAII GPU service (367 lines): owns persistent 4096x4096 D32_FLOAT Virtual Shadow Map physical page pool,
// toroidal clipmap epoch state, steady-frame TBDR bypass, live surface ledger invalidation, and async DMA telemetry.
#include "virtual-shadow-maps/service/VirtualShadowMapRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "virtual-shadow-maps/fn/AcquireVirtualShadowMapPipelines.hpp"
#include "virtual-shadow-maps/fn/ApplyVirtualShadowCounterWords.hpp"
#include "virtual-shadow-maps/fn/RecordVirtualShadowMapPasses.hpp"
#include "virtual-shadow-maps/fn/VirtualShadowMapResourceHelpers.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>

namespace derivean::render::virtualShadowMaps {

VirtualShadowMapRenderer::~VirtualShadowMapRenderer() {
    release();
}

bool VirtualShadowMapRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    if (device_ == nullptr) {
        return false;
    }
    pipelines_ = acquireVirtualShadowMapPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void VirtualShadowMapRenderer::release() noexcept {
    detail::releaseVirtualShadowMapResources(device_, resources_);
    pipelines_ = {};
    device_ = nullptr;
    committedEpochState_ = {};
    stagedEpochState_ = {};
    currentUniforms_ = {};
    telemetry_ = {};
    pendingInvalidationRegionCount_ = 0U;
    ledgerTracking_ = {};
    stagedConsumedInvalidationRegionCount_ = 0U;
    nextTelemetryRingSlotIndex_ = 0U;
    committedCameraViewProjection_ = glm::mat4{0.0f};
    committedCameraObserverAnchor_ = glm::vec3{0.0f, 0.0f, 0.0f};
    committedCameraViewportExtent_ = glm::uvec2{0U, 0U};
    stagedCameraViewProjection_ = glm::mat4{0.0f};
    stagedCameraObserverAnchor_ = glm::vec3{0.0f, 0.0f, 0.0f};
    stagedCameraViewportExtent_ = glm::uvec2{0U, 0U};
    lastMutationOrCameraChangeFrame_ = 0U;
    stagedLastMutationOrCameraChangeFrame_ = 0U;
    lastHarvestedFrameIndex_ = 0U;
    lastHarvestedDirtyOrDeferredCount_ = 1U;
    hasCommittedCameraPose_ = false;
    forceFullInvalidation_ = false;
    physicalAtlasClearedOnce_ = false;
    stagedPhysicalAtlasClearedOnce_ = false;
    stagedFullInvalidation_ = false;
    stagedSkipEmptyShadowRenderPass_ = false;
    hasPendingShadowRenderPass_ = false;
    hasPendingSubmission_ = false;
    activeForCurrentFrame_ = false;
}

void VirtualShadowMapRenderer::invalidateWorldRegion(const glm::vec3& centerAnchorMeters, float radiusMeters) noexcept {
    if (radiusMeters <= 0.0f) {
        return;
    }
    ++telemetry_.regionalInvalidationCount;
    if (pendingInvalidationRegionCount_ >= virtualShadowMaximumInvalidationRegions) {
        forceFullInvalidation_ = true;
        pendingInvalidationRegionCount_ = 0U;
        return;
    }
    pendingInvalidationRegions_[pendingInvalidationRegionCount_++] = VirtualShadowInvalidationRegion{
        .centerAnchorMeters = centerAnchorMeters,
        .radiusMeters = radiusMeters,
    };
}

void VirtualShadowMapRenderer::invalidateAllPages() noexcept {
    forceFullInvalidation_ = true;
    pendingInvalidationRegionCount_ = 0U;
}

bool VirtualShadowMapRenderer::prepareAndRecordComputePasses(
    SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const world::SurfaceFrameIdentity& currentFrameIdentity,
    const engine::surfaceExplorer::SurfaceRelief* relief, SDL_GPUBuffer* visibilityDepthBuffer,
    const adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrainRenderer, bool allowProgressiveStreaming,
    SDL_GPUBuffer* externalDirtyPageWorkListBuffer, SDL_GPUBuffer* externalPatchPageDrawPairsBuffer) noexcept {
    activeForCurrentFrame_ = false;
    hasPendingSubmission_ = false;
    hasPendingShadowRenderPass_ = false;
    stagedSkipEmptyShadowRenderPass_ = false;
    telemetry_.virtualShadowMapPassMilliseconds = 0.0;
    if (device_ == nullptr || commandBuffer == nullptr || !pipelines_.isComplete() ||
        visibilityDepthBuffer == nullptr || !adaptiveTerrainRenderer.isReadyForCurrentFrame() ||
        adaptiveTerrainRenderer.activePatchVerticesBuffer() == nullptr ||
        adaptiveTerrainRenderer.activePatchQuantizationBoundsBuffer() == nullptr ||
        adaptiveTerrainRenderer.activeQuadtreeCountersBuffer() == nullptr ||
        adaptiveTerrainRenderer.staticPatchIndexBuffer() == nullptr) {
        currentUniforms_ = {};
        telemetry_.activeLightSelector = virtualShadowLightSelectorNone;
        return true;
    }

    pollCompletedReadbacks();
    detail::trackVirtualShadowLiveSurfaceMutations(
        ledgerTracking_, surfaceUniforms, relief,
        [this](const glm::vec3& centerAnchorMeters, float radiusMeters) noexcept {
            invalidateWorldRegion(centerAnchorMeters, radiusMeters);
        },
        [this]() noexcept {
            invalidateAllPages();
        });

    const std::span<const VirtualShadowInvalidationRegion> pendingRegions(pendingInvalidationRegions_.data(),
                                                                          pendingInvalidationRegionCount_);
    const VirtualShadowUniformBuildResult buildResult =
        buildVirtualShadowMapUniforms(committedEpochState_, surfaceUniforms, currentFrameIdentity,
                                      allowProgressiveStreaming, forceFullInvalidation_, pendingRegions);
    currentUniforms_ = buildResult.uniforms;
    telemetry_.activeLightSelector =
        static_cast<std::uint32_t>(std::lround(buildResult.uniforms.lightDirectionAndActiveSelector.w));
    if (!buildResult.active) {
        return true;
    }
    if (!detail::ensureVirtualShadowMapResourcesAllocated(device_, resources_, externalDirtyPageWorkListBuffer,
                                                          externalPatchPageDrawPairsBuffer)) {
        currentUniforms_ = {};
        return false;
    }

    const glm::vec3 currentObserverAnchor(surfaceUniforms.eyeMetersAndRadius);
    const glm::uvec2 currentViewportExtent{cameraFrameUniforms.viewportExtentAndReserved.x,
                                           cameraFrameUniforms.viewportExtentAndReserved.y};
    const bool cameraPoseUnchanged = hasCommittedCameraPose_ &&
                                     committedCameraViewProjection_ == surfaceUniforms.viewProjection &&
                                     committedCameraObserverAnchor_ == currentObserverAnchor &&
                                     committedCameraViewportExtent_ == currentViewportExtent;
    const bool sceneOrCameraChanged = buildResult.triggeredFullInvalidation ||
                                      buildResult.consumedInvalidationRegionCount > 0U || !cameraPoseUnchanged;
    const bool skipEmptyShadowRenderPass = physicalAtlasClearedOnce_ && !sceneOrCameraChanged &&
                                           lastHarvestedFrameIndex_ >= lastMutationOrCameraChangeFrame_ &&
                                           lastHarvestedDirtyOrDeferredCount_ == 0U;
    if (skipEmptyShadowRenderPass) {
        // Zero the dirty-page allocation budget whenever Pass 4/5 are bypassed so Pass 3 refreshes MRU timestamps on
        // cached hits without stamping ValidDepth on newly exposed jitter/animated pages, incrementing deferred counts
        // to wake Pass 4/5 cleanly on the next frame.
        currentUniforms_.frameAndBudgetParameters.y = 0U;
    }

    const auto started = std::chrono::steady_clock::now();
    const detail::VirtualShadowPassRecordInputs recordInputs{
        .commandBuffer = commandBuffer,
        .pipelines = &pipelines_,
        .resources = &resources_,
        .virtualShadowUniforms = &currentUniforms_,
        .cameraFrameUniforms = &cameraFrameUniforms,
        .surfaceUniforms = &surfaceUniforms,
        .visibilityDepthBuffer = visibilityDepthBuffer,
        .adaptiveTerrainPatchVerticesBuffer = adaptiveTerrainRenderer.activePatchVerticesBuffer(),
        .adaptiveTerrainPatchQuantizationBoundsBuffer = adaptiveTerrainRenderer.activePatchQuantizationBoundsBuffer(),
        .adaptiveTerrainQuadtreeCountersBuffer = adaptiveTerrainRenderer.activeQuadtreeCountersBuffer(),
        .adaptiveTerrainStaticPatchIndexBuffer = adaptiveTerrainRenderer.staticPatchIndexBuffer(),
        .clearEntirePhysicalAtlasOnce = !physicalAtlasClearedOnce_,
        .skipEmptyShadowRenderPass = skipEmptyShadowRenderPass,
    };
    if (!detail::recordVirtualShadowMapComputePasses(recordInputs)) {
        currentUniforms_ = {};
        return false;
    }
    telemetry_.virtualShadowMapPassMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();

    stagedEpochState_ = buildResult.nextEpochState;
    stagedFullInvalidation_ = buildResult.triggeredFullInvalidation;
    stagedConsumedInvalidationRegionCount_ = buildResult.consumedInvalidationRegionCount;
    stagedPhysicalAtlasClearedOnce_ = true;
    stagedSkipEmptyShadowRenderPass_ = skipEmptyShadowRenderPass;
    stagedCameraViewProjection_ = surfaceUniforms.viewProjection;
    stagedCameraObserverAnchor_ = currentObserverAnchor;
    stagedCameraViewportExtent_ = currentViewportExtent;
    stagedLastMutationOrCameraChangeFrame_ =
        sceneOrCameraChanged ? buildResult.nextEpochState.frameCounter : lastMutationOrCameraChangeFrame_;
    hasPendingShadowRenderPass_ = true;
    hasPendingSubmission_ = true;
    activeForCurrentFrame_ = true;
    return true;
}

bool VirtualShadowMapRenderer::recordShadowRenderPass(
    SDL_GPUCommandBuffer* commandBuffer, const world::PlanetSurfaceUniforms& surfaceUniforms,
    const adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrainRenderer) noexcept {
    if (!hasPendingShadowRenderPass_) {
        return true;
    }
    hasPendingShadowRenderPass_ = false;
    const auto started = std::chrono::steady_clock::now();
    const detail::VirtualShadowPassRecordInputs recordInputs{
        .commandBuffer = commandBuffer,
        .pipelines = &pipelines_,
        .resources = &resources_,
        .virtualShadowUniforms = &currentUniforms_,
        .surfaceUniforms = &surfaceUniforms,
        .adaptiveTerrainPatchVerticesBuffer = adaptiveTerrainRenderer.activePatchVerticesBuffer(),
        .adaptiveTerrainPatchQuantizationBoundsBuffer = adaptiveTerrainRenderer.activePatchQuantizationBoundsBuffer(),
        .adaptiveTerrainStaticPatchIndexBuffer = adaptiveTerrainRenderer.staticPatchIndexBuffer(),
        .clearEntirePhysicalAtlasOnce = !physicalAtlasClearedOnce_,
        .skipEmptyShadowRenderPass = stagedSkipEmptyShadowRenderPass_,
    };
    if (!detail::recordVirtualShadowMapRasterPass(recordInputs)) {
        activeForCurrentFrame_ = false;
        hasPendingSubmission_ = false;
        currentUniforms_ = {};
        return false;
    }
    telemetry_.virtualShadowMapPassMilliseconds +=
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
    return true;
}

bool VirtualShadowMapRenderer::prepareAndRecordPasses(
    SDL_GPUCommandBuffer* commandBuffer, const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const world::PlanetSurfaceUniforms& surfaceUniforms, const world::SurfaceFrameIdentity& currentFrameIdentity,
    const engine::surfaceExplorer::SurfaceRelief* relief, SDL_GPUBuffer* visibilityDepthBuffer,
    const adaptiveTerrain::AdaptiveTerrainRenderer& adaptiveTerrainRenderer, bool allowProgressiveStreaming,
    SDL_GPUBuffer* externalDirtyPageWorkListBuffer, SDL_GPUBuffer* externalPatchPageDrawPairsBuffer) noexcept {
    if (!prepareAndRecordComputePasses(commandBuffer, cameraFrameUniforms, surfaceUniforms, currentFrameIdentity,
                                       relief, visibilityDepthBuffer, adaptiveTerrainRenderer,
                                       allowProgressiveStreaming, externalDirtyPageWorkListBuffer,
                                       externalPatchPageDrawPairsBuffer)) {
        return false;
    }
    return recordShadowRenderPass(commandBuffer, surfaceUniforms, adaptiveTerrainRenderer);
}

void VirtualShadowMapRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingSubmission_) {
        committedEpochState_ = stagedEpochState_;
        committedCameraViewProjection_ = stagedCameraViewProjection_;
        committedCameraObserverAnchor_ = stagedCameraObserverAnchor_;
        committedCameraViewportExtent_ = stagedCameraViewportExtent_;
        lastMutationOrCameraChangeFrame_ = stagedLastMutationOrCameraChangeFrame_;
        hasCommittedCameraPose_ = true;
        physicalAtlasClearedOnce_ = physicalAtlasClearedOnce_ || stagedPhysicalAtlasClearedOnce_;
        if (stagedFullInvalidation_) {
            ++telemetry_.fullInvalidationCount;
            forceFullInvalidation_ = false;
            pendingInvalidationRegionCount_ = 0U;
        } else if (stagedConsumedInvalidationRegionCount_ > 0U) {
            const std::uint32_t removeCount =
                std::min(stagedConsumedInvalidationRegionCount_, pendingInvalidationRegionCount_);
            const std::uint32_t remainingCount = pendingInvalidationRegionCount_ - removeCount;
            for (std::uint32_t index = 0U; index < remainingCount; ++index) {
                pendingInvalidationRegions_[index] = pendingInvalidationRegions_[index + removeCount];
            }
            pendingInvalidationRegionCount_ = remainingCount;
        }
        enqueueAsyncTelemetryReadback();
    } else if (!wasSubmitted) {
        activeForCurrentFrame_ = false;
    }
    hasPendingSubmission_ = false;
    hasPendingShadowRenderPass_ = false;
    stagedFullInvalidation_ = false;
    stagedSkipEmptyShadowRenderPass_ = false;
    stagedConsumedInvalidationRegionCount_ = 0U;
    stagedPhysicalAtlasClearedOnce_ = false;
    pollCompletedReadbacks();
}

void VirtualShadowMapRenderer::applyCounterWordsToTelemetry(
    const std::array<std::uint32_t, virtualShadowCounterWordCount>& words) noexcept {
    static_cast<void>(applyVirtualShadowCounterWords(telemetry_, lastHarvestedFrameIndex_,
                                                     lastHarvestedDirtyOrDeferredCount_, words));
}

void VirtualShadowMapRenderer::harvestTelemetryReadbackSlot(VirtualShadowTelemetryReadbackSlot& slot) noexcept {
    if (device_ == nullptr || slot.downloadTransferBuffer == nullptr) {
        return;
    }
    if (const void* mapped = SDL_MapGPUTransferBuffer(device_, slot.downloadTransferBuffer, false); mapped != nullptr) {
        std::array<std::uint32_t, virtualShadowCounterWordCount> counterWords{};
        std::memcpy(counterWords.data(), mapped, sizeof(counterWords));
        SDL_UnmapGPUTransferBuffer(device_, slot.downloadTransferBuffer);
        applyCounterWordsToTelemetry(counterWords);
    }
    if (slot.pendingFence != nullptr) {
        SDL_ReleaseGPUFence(device_, slot.pendingFence);
        slot.pendingFence = nullptr;
    }
    slot.inFlight = false;
}

void VirtualShadowMapRenderer::pollCompletedReadbacks() noexcept {
    if (device_ == nullptr || !resources_.isComplete()) {
        return;
    }
    for (VirtualShadowTelemetryReadbackSlot& slot : resources_.telemetryRingSlots) {
        if (slot.inFlight && slot.pendingFence != nullptr && SDL_QueryGPUFence(device_, slot.pendingFence)) {
            harvestTelemetryReadbackSlot(slot);
        }
    }
}

void VirtualShadowMapRenderer::enqueueAsyncTelemetryReadback() noexcept {
    if (device_ == nullptr || !resources_.isComplete()) {
        return;
    }
    VirtualShadowTelemetryReadbackSlot& slot = resources_.telemetryRingSlots[nextTelemetryRingSlotIndex_];
    if (slot.inFlight) {
        if (slot.pendingFence != nullptr && SDL_QueryGPUFence(device_, slot.pendingFence)) {
            harvestTelemetryReadbackSlot(slot);
        } else {
            return;
        }
    }
    SDL_GPUCommandBuffer* copyCommandBuffer = SDL_AcquireGPUCommandBuffer(device_);
    if (copyCommandBuffer == nullptr) {
        return;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(copyCommandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(copyCommandBuffer);
        return;
    }
    const SDL_GPUBufferRegion sourceRegion{
        .buffer = resources_.indirectDrawAndCountersBuffer,
        .offset = 0U,
        .size = virtualShadowCounterWordCount * sizeof(std::uint32_t),
    };
    const SDL_GPUTransferBufferLocation destinationLocation{
        .transfer_buffer = slot.downloadTransferBuffer,
        .offset = 0U,
    };
    SDL_DownloadFromGPUBuffer(copyPass, &sourceRegion, &destinationLocation);
    SDL_EndGPUCopyPass(copyPass);
    slot.pendingFence = SDL_SubmitGPUCommandBufferAndAcquireFence(copyCommandBuffer);
    slot.inFlight = (slot.pendingFence != nullptr);
    if (slot.inFlight) {
        nextTelemetryRingSlotIndex_ = (nextTelemetryRingSlotIndex_ + 1U) % virtualShadowTelemetryRingSlotCount;
    }
}

VirtualShadowMapTelemetry VirtualShadowMapRenderer::readbackTelemetrySynchronously() noexcept {
    if (device_ == nullptr || !resources_.isComplete()) {
        return telemetry_;
    }
    for (VirtualShadowTelemetryReadbackSlot& slot : resources_.telemetryRingSlots) {
        if (slot.inFlight && slot.pendingFence != nullptr) {
            SDL_WaitForGPUFences(device_, true, &slot.pendingFence, 1U);
            harvestTelemetryReadbackSlot(slot);
        }
    }
    return telemetry_;
}

} // namespace derivean::render::virtualShadowMaps
