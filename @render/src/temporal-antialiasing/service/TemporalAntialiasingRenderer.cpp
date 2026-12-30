// Cohesive RAII GPU service (296 lines): owns portable TAA pipelines, ping-pong linear HDR history, reusable
// half-resolution motion vectors & disocclusion confidence (shared with #621 SDF GI), and chart re-anchor history.
#include "temporal-antialiasing/service/TemporalAntialiasingRenderer.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "temporal-antialiasing/fn/HaltonSubPixelJitter.hpp"
#include "temporal-antialiasing/fn/RecordTemporalAntialiasingPasses.hpp"
#include "temporal-antialiasing/fn/TemporalAntialiasingResourceHelpers.hpp"

#include <algorithm>

namespace derivean::render::temporalAntialiasing {

TemporalAntialiasingRenderer::~TemporalAntialiasingRenderer() {
    release();
}

bool TemporalAntialiasingRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (isInitialized()) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }

    generateMotionVectorsPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/temporal-antialiasing/GenerateTemporalMotionVectors.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 3U,
        .uniformBufferCount = 1U,
        .threadCountX = temporalAntialiasingComputeThreadGroupSize,
        .threadCountY = temporalAntialiasingComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 2U,
    });
    resolveTemporalAntialiasingPipeline_ = graphicsDevice.acquireCachedComputePipeline({
        .resourcePath = "shader/temporal-antialiasing/ResolveTemporalAntialiasing.comp",
        .readOnlyStorageBufferCount = 1U,
        .readWriteStorageTextureCount = 1U,
        .uniformBufferCount = 1U,
        .threadCountX = temporalAntialiasingComputeThreadGroupSize,
        .threadCountY = temporalAntialiasingComputeThreadGroupSize,
        .threadCountZ = 1U,
        .samplerCount = 4U,
    });

    const SDL_GPUBufferCreateInfo fallbackBufferDescription{
        .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
        .size = 16U,
        .props = 0U,
    };
    fallbackVisibilityDepthBuffer_ = SDL_CreateGPUBuffer(device_, &fallbackBufferDescription);
    fallbackPostOpaqueDepthTexture_ =
        device::createTexture2d(device_, 1U, 1U, SDL_GPU_TEXTUREFORMAT_R32_FLOAT,
                                SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER);
    fallbackPostOpaqueDepthCleared_ = false;
    pendingFallbackPostOpaqueDepthCleared_ = false;
    if (generateMotionVectorsPipeline_ == nullptr || resolveTemporalAntialiasingPipeline_ == nullptr ||
        fallbackVisibilityDepthBuffer_ == nullptr || fallbackPostOpaqueDepthTexture_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void TemporalAntialiasingRenderer::release() noexcept {
    detail::releaseTemporalAntialiasingResources(device_, resources_);
    if (device_ != nullptr && fallbackVisibilityDepthBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(device_, fallbackVisibilityDepthBuffer_);
    }
    device::releaseTextureIfValid(device_, fallbackPostOpaqueDepthTexture_);
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    generateMotionVectorsPipeline_ = nullptr;
    resolveTemporalAntialiasingPipeline_ = nullptr;
    fallbackVisibilityDepthBuffer_ = nullptr;
    fallbackPostOpaqueDepthCleared_ = false;
    pendingFallbackPostOpaqueDepthCleared_ = false;
    invalidateHistory();
}

void TemporalAntialiasingRenderer::invalidateHistory() noexcept {
    committedCameraSnapshot_ = {};
    committedWriteSlotIndex_ = 0U;
    committedHaltonPhaseIndex_ = 0U;
    committedAccumulatedFrameCount_ = 0U;
    committedFrameSequenceIndex_ = 0U;
    hasPendingCommit_ = false;
    pendingCameraSnapshot_ = {};
    activeResolvedColorTexture_ = nullptr;
    activeHalfResolutionLinearDepthTexture_ = nullptr;
    activePreviousHalfResolutionLinearDepthTexture_ = nullptr;
    hasPreparedOpaqueMotionVectors_ = false;
    preparedOpaqueWriteSlotIndex_ = 0U;
    activeContrastAdaptiveSharpeningStrength_ = 0.0f;
    lastPreparedFrameResetHistory_ = true;
    lastMotionVectorEncodeMilliseconds_ = 0.0;
    lastResolveEncodeMilliseconds_ = 0.0;
}

void TemporalAntialiasingRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingCommit_) {
        committedCameraSnapshot_ = pendingCameraSnapshot_;
        committedWriteSlotIndex_ = pendingWriteSlotIndex_;
        committedHaltonPhaseIndex_ = pendingHaltonPhaseIndex_;
        committedAccumulatedFrameCount_ = pendingAccumulatedFrameCount_;
        committedFrameSequenceIndex_ = pendingFrameSequenceIndex_;
    }
    if (wasSubmitted && pendingFallbackPostOpaqueDepthCleared_) {
        fallbackPostOpaqueDepthCleared_ = true;
    }
    pendingFallbackPostOpaqueDepthCleared_ = false;
    hasPendingCommit_ = false;
    hasPreparedOpaqueMotionVectors_ = false;
}

TemporalAntialiasingPreparedFrame TemporalAntialiasingRenderer::prepareFrame(
    const TemporalAntialiasingCameraSnapshot& currentCameraSnapshot, bool enabled) noexcept {
    activeResolvedColorTexture_ = nullptr;
    activeHalfResolutionLinearDepthTexture_ = nullptr;
    activePreviousHalfResolutionLinearDepthTexture_ = nullptr;
    hasPreparedOpaqueMotionVectors_ = false;
    preparedOpaqueWriteSlotIndex_ = 0U;
    activeContrastAdaptiveSharpeningStrength_ = 0.0f;
    lastMotionVectorEncodeMilliseconds_ = 0.0;
    lastResolveEncodeMilliseconds_ = 0.0;
    hasPendingCommit_ = false;

    TemporalAntialiasingPreparedFrame prepared{};
    if (!enabled || !isInitialized() || !currentCameraSnapshot.valid || currentCameraSnapshot.targetWidthPixels == 0U ||
        currentCameraSnapshot.targetHeightPixels == 0U) {
        invalidateHistory();
        return prepared;
    }

    const bool resourcesAlreadyMatching =
        resources_.isAllocatedFor(currentCameraSnapshot.targetWidthPixels, currentCameraSnapshot.targetHeightPixels);
    const bool resetHistory =
        !resourcesAlreadyMatching || shouldResetTemporalHistory(committedCameraSnapshot_, currentCameraSnapshot);
    const std::uint32_t nextHaltonPhaseIndex =
        resetHistory ? (temporalAntialiasingHaltonPhaseCount - 1U)
                     : ((committedHaltonPhaseIndex_ + 1U) % temporalAntialiasingHaltonPhaseCount);
    const std::uint32_t nextAccumulatedCount =
        resetHistory ? 0U : std::min(committedAccumulatedFrameCount_ + 1U, 1024U);
    const std::uint32_t readSlotIndex = resetHistory ? 1U : committedWriteSlotIndex_;
    const std::uint32_t writeSlotIndex = resetHistory ? 0U : (1U - committedWriteSlotIndex_);

    const bool hasCustomViewport = currentCameraSnapshot.viewport && currentCameraSnapshot.viewport->w > 0 &&
                                   currentCameraSnapshot.viewport->h > 0;
    const std::uint32_t viewportWidthPixels = hasCustomViewport
                                                  ? static_cast<std::uint32_t>(currentCameraSnapshot.viewport->w)
                                                  : currentCameraSnapshot.targetWidthPixels;
    const std::uint32_t viewportHeightPixels = hasCustomViewport
                                                   ? static_cast<std::uint32_t>(currentCameraSnapshot.viewport->h)
                                                   : currentCameraSnapshot.targetHeightPixels;

    const glm::vec2 jitterPixels = computeHaltonSubPixelJitterPixels(nextHaltonPhaseIndex, resetHistory);
    const glm::vec2 jitterNormalizedDevice =
        convertPixelJitterToNormalizedDevice(jitterPixels, viewportWidthPixels, viewportHeightPixels);

    prepared.active = true;
    prepared.resetHistory = resetHistory;
    prepared.haltonPhaseIndex = nextHaltonPhaseIndex;
    prepared.accumulatedHistoryFrameCount = nextAccumulatedCount;
    prepared.writeHistorySlotIndex = writeSlotIndex;
    prepared.readHistorySlotIndex = readSlotIndex;
    prepared.subPixelJitterPixels = jitterPixels;
    prepared.subPixelJitterNormalizedDevice = jitterNormalizedDevice;
    prepared.previousUnjitteredViewProjectionInCurrentChart =
        resetHistory
            ? buildPreviousUnjitteredViewProjectionInCurrentChart(currentCameraSnapshot, currentCameraSnapshot)
            : buildPreviousUnjitteredViewProjectionInCurrentChart(committedCameraSnapshot_, currentCameraSnapshot);
    prepared.cameraSnapshot = currentCameraSnapshot;
    lastPreparedFrameResetHistory_ = resetHistory;
    return prepared;
}

bool TemporalAntialiasingRenderer::recordOpaqueMotionVectorsPass(
    SDL_GPUCommandBuffer* commandBuffer, const TemporalAntialiasingPreparedFrame& preparedFrame,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms, SDL_GPUBuffer* visibilityDepthBuffer,
    bool hasVisibilityDepth) noexcept {
    hasPreparedOpaqueMotionVectors_ = false;
    activePreviousHalfResolutionLinearDepthTexture_ = nullptr;
    if (!preparedFrame.active || !isInitialized() || commandBuffer == nullptr) {
        return true;
    }
    if (!detail::ensureTemporalAntialiasingResourcesAllocated(device_, preparedFrame.cameraSnapshot.targetWidthPixels,
                                                              preparedFrame.cameraSnapshot.targetHeightPixels,
                                                              resources_)) {
        return false;
    }
    if (!fallbackPostOpaqueDepthCleared_) {
        if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackPostOpaqueDepthTexture_, 0.0f)) {
            return false;
        }
        pendingFallbackPostOpaqueDepthCleared_ = true;
    }
    const bool validVisibilityDepth = hasVisibilityDepth && visibilityDepthBuffer != nullptr;
    const TemporalAntialiasingFrameUniforms frameUniforms = detail::buildTemporalAntialiasingFrameUniforms(
        preparedFrame, cameraFrameUniforms, resources_, committedFrameSequenceIndex_ + 1U, validVisibilityDepth, false);
    SDL_GPUBuffer* const boundDepthBuffer =
        validVisibilityDepth ? visibilityDepthBuffer : fallbackVisibilityDepthBuffer_;
    SDL_GPUTexture* const previousDepthTexture =
        resources_.halfResolutionLinearDepthTextures[preparedFrame.readHistorySlotIndex];
    SDL_GPUTexture* const currentDepthTexture =
        resources_.halfResolutionLinearDepthTextures[preparedFrame.writeHistorySlotIndex];
    if (!detail::recordTemporalMotionVectorComputePass(
            commandBuffer, generateMotionVectorsPipeline_, nearestClampSampler_, previousDepthTexture,
            fallbackPostOpaqueDepthTexture_, boundDepthBuffer, resources_, currentDepthTexture, frameUniforms,
            lastMotionVectorEncodeMilliseconds_)) {
        return false;
    }
    activeHalfResolutionLinearDepthTexture_ = currentDepthTexture;
    activePreviousHalfResolutionLinearDepthTexture_ = previousDepthTexture;
    hasPreparedOpaqueMotionVectors_ = true;
    preparedOpaqueWriteSlotIndex_ = preparedFrame.writeHistorySlotIndex;
    return true;
}

bool TemporalAntialiasingRenderer::recordPasses(
    SDL_GPUCommandBuffer* commandBuffer, const TemporalAntialiasingPreparedFrame& preparedFrame,
    const visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    SDL_GPUTexture* currentSceneColorTexture, SDL_GPUBuffer* visibilityDepthBuffer, bool hasVisibilityDepth,
    SDL_GPUTexture* postOpaqueDepthTexture) noexcept {
    if (!preparedFrame.active || !isInitialized() || commandBuffer == nullptr || currentSceneColorTexture == nullptr) {
        return false;
    }
    if (!detail::ensureTemporalAntialiasingResourcesAllocated(device_, preparedFrame.cameraSnapshot.targetWidthPixels,
                                                              preparedFrame.cameraSnapshot.targetHeightPixels,
                                                              resources_)) {
        return false;
    }
    if (!fallbackPostOpaqueDepthCleared_ && !pendingFallbackPostOpaqueDepthCleared_) {
        if (!device::clearSinglePixelFallbackTexture(commandBuffer, fallbackPostOpaqueDepthTexture_, 0.0f)) {
            return false;
        }
        pendingFallbackPostOpaqueDepthCleared_ = true;
    }

    const bool validVisibilityDepth = hasVisibilityDepth && visibilityDepthBuffer != nullptr;
    const bool validPostOpaqueDepth = postOpaqueDepthTexture != nullptr;
    const TemporalAntialiasingFrameUniforms frameUniforms = detail::buildTemporalAntialiasingFrameUniforms(
        preparedFrame, cameraFrameUniforms, resources_, committedFrameSequenceIndex_ + 1U, validVisibilityDepth,
        validPostOpaqueDepth);
    SDL_GPUBuffer* const boundDepthBuffer =
        validVisibilityDepth ? visibilityDepthBuffer : fallbackVisibilityDepthBuffer_;
    SDL_GPUTexture* const boundPostOpaqueDepthTexture =
        validPostOpaqueDepth ? postOpaqueDepthTexture : fallbackPostOpaqueDepthTexture_;
    SDL_GPUTexture* const previousDepthTexture =
        resources_.halfResolutionLinearDepthTextures[preparedFrame.readHistorySlotIndex];
    SDL_GPUTexture* const currentDepthTexture =
        resources_.halfResolutionLinearDepthTextures[preparedFrame.writeHistorySlotIndex];
    SDL_GPUTexture* const previousHistoryColorTexture =
        resources_.historyColorTextures[preparedFrame.readHistorySlotIndex];
    SDL_GPUTexture* const resolvedHistoryColorTexture =
        resources_.historyColorTextures[preparedFrame.writeHistorySlotIndex];

    const bool canReuseOpaqueMotionVectors = hasPreparedOpaqueMotionVectors_ && !validPostOpaqueDepth &&
                                             preparedOpaqueWriteSlotIndex_ == preparedFrame.writeHistorySlotIndex;
    if (!canReuseOpaqueMotionVectors &&
        !detail::recordTemporalMotionVectorComputePass(
            commandBuffer, generateMotionVectorsPipeline_, nearestClampSampler_, previousDepthTexture,
            boundPostOpaqueDepthTexture, boundDepthBuffer, resources_, currentDepthTexture, frameUniforms,
            lastMotionVectorEncodeMilliseconds_)) {
        return false;
    }
    if (!detail::recordTemporalResolveComputePass(
            commandBuffer, resolveTemporalAntialiasingPipeline_, nearestClampSampler_, linearClampSampler_,
            currentSceneColorTexture, previousHistoryColorTexture, previousDepthTexture, boundPostOpaqueDepthTexture,
            boundDepthBuffer, resolvedHistoryColorTexture, frameUniforms, lastResolveEncodeMilliseconds_)) {
        return false;
    }

    activeResolvedColorTexture_ = resolvedHistoryColorTexture;
    activeHalfResolutionLinearDepthTexture_ = currentDepthTexture;
    // Ramp post-TAA RCAS sharpening smoothly over the first 2 converged frames so Frame 0 cuts stay unsharpened.
    const float sharpeningRamp =
        std::clamp(static_cast<float>(preparedFrame.accumulatedHistoryFrameCount) * 0.5f, 0.0f, 1.0f);
    activeContrastAdaptiveSharpeningStrength_ = temporalAntialiasingContrastAdaptiveSharpeningStrength * sharpeningRamp;

    pendingCameraSnapshot_ = preparedFrame.cameraSnapshot;
    pendingWriteSlotIndex_ = preparedFrame.writeHistorySlotIndex;
    pendingHaltonPhaseIndex_ = preparedFrame.haltonPhaseIndex;
    pendingAccumulatedFrameCount_ = preparedFrame.accumulatedHistoryFrameCount;
    pendingFrameSequenceIndex_ = committedFrameSequenceIndex_ + 1U;
    hasPendingCommit_ = true;
    return true;
}

} // namespace derivean::render::temporalAntialiasing
