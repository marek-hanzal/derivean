#include "temporal-super-resolution/service/TemporalSuperResolutionPass.hpp"

#include "device/fn/GpuFallbackTextureHelpers.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "temporal-super-resolution/fn/RecordTemporalSuperResolutionPasses.hpp"
#include "temporal-super-resolution/fn/TemporalSuperResolutionFramePlanning.hpp"

namespace derivean::render::temporalSuperResolution {

TemporalSuperResolutionPass::~TemporalSuperResolutionPass() {
    release();
}

bool TemporalSuperResolutionPass::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (isInitialized()) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }
    pipelines_ = acquireTemporalSuperResolutionComputePipelines(graphicsDevice);
    if (!pipelines_.isComplete()) {
        release();
        return false;
    }
    return true;
}

void TemporalSuperResolutionPass::releaseRenderTargets() noexcept {
    device::releaseTextureIfValid(device_, internalSceneColorTexture_);
    for (SDL_GPUTexture*& motionTexture : motionAndDepthTextures_) {
        device::releaseTextureIfValid(device_, motionTexture);
    }
    for (SDL_GPUTexture*& historyTexture : historyColorTextures_) {
        device::releaseTextureIfValid(device_, historyTexture);
    }
    internalSceneColorFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    backingWidthPixels_ = 0U;
    backingHeightPixels_ = 0U;
    readBufferIndex_ = 0U;
    committedHistory_ = {};
    pendingHistory_ = {};
    hasPendingCommit_ = false;
    accumulatedFrameCount_ = 0U;
}

void TemporalSuperResolutionPass::release() noexcept {
    releaseRenderTargets();
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    pipelines_ = {};
    textureAllocationCount_ = 0U;
    jitterFrameCounter_ = 0U;
    governorState_ = {};
    latestTelemetry_ = {};
    historyResetQueued_ = false;
}

void TemporalSuperResolutionPass::resetHistory() noexcept {
    committedHistory_.valid = false;
    pendingHistory_.valid = false;
    hasPendingCommit_ = false;
    historyResetQueued_ = true;
    accumulatedFrameCount_ = 0U;
    jitterFrameCounter_ = 0U;
}

void TemporalSuperResolutionPass::recordObservedGpuFrameMilliseconds(double gpuFrameMilliseconds) noexcept {
    recordTemporalGovernorSample(governorState_, gpuFrameMilliseconds);
}

bool TemporalSuperResolutionPass::ensureBackingTextures(std::uint32_t backingWidthPixels,
                                                        std::uint32_t backingHeightPixels,
                                                        SDL_GPUTextureFormat internalSceneColorFormat) noexcept {
    if (device_ == nullptr || backingWidthPixels == 0U || backingHeightPixels == 0U ||
        internalSceneColorFormat == SDL_GPU_TEXTUREFORMAT_INVALID) {
        return false;
    }
    if (internalSceneColorTexture_ != nullptr && motionAndDepthTextures_[0U] != nullptr &&
        motionAndDepthTextures_[1U] != nullptr && historyColorTextures_[0U] != nullptr &&
        historyColorTextures_[1U] != nullptr && backingWidthPixels_ == backingWidthPixels &&
        backingHeightPixels_ == backingHeightPixels && internalSceneColorFormat_ == internalSceneColorFormat) {
        return true;
    }
    releaseRenderTargets();

    constexpr SDL_GPUTextureUsageFlags sceneColorUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    constexpr SDL_GPUTextureUsageFlags storageSampleUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    internalSceneColorTexture_ = device::createTexture2d(device_, backingWidthPixels, backingHeightPixels,
                                                         internalSceneColorFormat, sceneColorUsage);
    for (std::size_t slotIndex = 0U; slotIndex < 2U; ++slotIndex) {
        motionAndDepthTextures_[slotIndex] = device::createTexture2d(
            device_, backingWidthPixels, backingHeightPixels, temporalMotionAndDepthTextureFormat, storageSampleUsage);
        historyColorTextures_[slotIndex] = device::createTexture2d(device_, backingWidthPixels, backingHeightPixels,
                                                                   temporalHistoryTextureFormat, storageSampleUsage);
    }
    if (internalSceneColorTexture_ == nullptr || motionAndDepthTextures_[0U] == nullptr ||
        motionAndDepthTextures_[1U] == nullptr || historyColorTextures_[0U] == nullptr ||
        historyColorTextures_[1U] == nullptr) {
        releaseRenderTargets();
        return false;
    }
    backingWidthPixels_ = backingWidthPixels;
    backingHeightPixels_ = backingHeightPixels;
    internalSceneColorFormat_ = internalSceneColorFormat;
    ++textureAllocationCount_;
    return true;
}

bool TemporalSuperResolutionPass::prepareFrame(const TemporalSuperResolutionFrameRequest& request,
                                               TemporalSuperResolutionFramePlan& framePlanOut) noexcept {
    framePlanOut = {};
    if (!isInitialized() || request.backingWidthPixels == 0U || request.backingHeightPixels == 0U) {
        return false;
    }

    const SDL_Rect displayViewport =
        resolveClampedDisplayViewport(request.backingWidthPixels, request.backingHeightPixels, request.displayViewport);
    const auto displayWidthPixels = static_cast<std::uint32_t>(displayViewport.w);
    const auto displayHeightPixels = static_cast<std::uint32_t>(displayViewport.h);

    synchronizeTemporalGovernorConfiguration(governorState_, request.settings.mode, request.settings.fixedRenderScale,
                                             displayWidthPixels, displayHeightPixels,
                                             request.settings.activeTargetFrameRateHertz);
    if (request.observedGpuFrameMilliseconds > 0.0) {
        recordTemporalGovernorSample(governorState_, request.observedGpuFrameMilliseconds);
    }

    if (request.settings.mode == TemporalResolutionMode::Native) {
        // Native mode renders unjittered 1:1 display resolution directly into the HDR scene target with zero TSR
        // compute overhead and zero temporal blending, preserving pixel-exact ground truth while keeping any already
        // allocated backing textures alive for zero-reallocation mode switching.
        committedHistory_.valid = false;
        pendingHistory_.valid = false;
        hasPendingCommit_ = false;
        historyResetQueued_ = false;
        accumulatedFrameCount_ = 0U;
        jitterFrameCounter_ = 0U;
        buildNativePassthroughTemporalFramePlan(request, displayViewport, governorState_, textureAllocationCount_,
                                                framePlanOut, latestTelemetry_);
        return true;
    }

    if (!ensureBackingTextures(request.backingWidthPixels, request.backingHeightPixels,
                               request.internalSceneColorFormat)) {
        return false;
    }

    const bool historyValid =
        evaluateTemporalHistoryContinuity(committedHistory_, historyResetQueued_, request, displayViewport);
    buildActiveTemporalFramePlan(request, displayViewport, backingWidthPixels_, backingHeightPixels_,
                                 internalSceneColorTexture_, governorState_, committedHistory_, historyValid,
                                 jitterFrameCounter_, accumulatedFrameCount_, textureAllocationCount_, framePlanOut,
                                 pendingHistory_, latestTelemetry_);
    hasPendingCommit_ = true;
    return true;
}

bool TemporalSuperResolutionPass::recordTemporalResolveAndSharpen(
    SDL_GPUCommandBuffer* commandBuffer, const TemporalSuperResolutionFramePlan& framePlan,
    SDL_GPUTexture* currentHardwareDepthTexture, SDL_GPUTexture* destinationHdrSceneTexture,
    SDL_GPUTextureFormat destinationHdrSceneFormat) noexcept {
    if (!isInitialized() || !framePlan.active || commandBuffer == nullptr || currentHardwareDepthTexture == nullptr ||
        destinationHdrSceneTexture == nullptr) {
        return false;
    }
    const std::uint32_t writeBufferIndex = 1U - readBufferIndex_;
    return detail::recordTemporalSuperResolutionPasses(
        *graphicsDevice_, commandBuffer, pipelines_, linearClampSampler_, nearestClampSampler_, framePlan,
        currentHardwareDepthTexture, motionAndDepthTextures_[readBufferIndex_],
        motionAndDepthTextures_[writeBufferIndex], historyColorTextures_[readBufferIndex_],
        historyColorTextures_[writeBufferIndex], destinationHdrSceneTexture, destinationHdrSceneFormat);
}

void TemporalSuperResolutionPass::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingCommit_) {
        readBufferIndex_ = 1U - readBufferIndex_;
        if (latestTelemetry_.historyValid) {
            ++accumulatedFrameCount_;
            ++jitterFrameCounter_;
        } else {
            accumulatedFrameCount_ = 1U;
            jitterFrameCounter_ = 1U;
        }
        committedHistory_ = pendingHistory_;
        historyResetQueued_ = false;
    }
    hasPendingCommit_ = false;
}

TemporalSuperResolutionTelemetry TemporalSuperResolutionPass::telemetry() const noexcept {
    return latestTelemetry_;
}

std::size_t TemporalSuperResolutionPass::allocatedGpuBytes() const noexcept {
    if (backingWidthPixels_ == 0U || backingHeightPixels_ == 0U) {
        return 0U;
    }
    const std::size_t texelCount =
        static_cast<std::size_t>(backingWidthPixels_) * static_cast<std::size_t>(backingHeightPixels_);
    const std::size_t internalSceneBytesPerTexel =
        internalSceneColorFormat_ == SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT ? 8ULL : 4ULL;
    std::size_t totalBytes = 0U;
    if (internalSceneColorTexture_ != nullptr) {
        totalBytes += texelCount * internalSceneBytesPerTexel;
    }
    for (SDL_GPUTexture* motionTexture : motionAndDepthTextures_) {
        if (motionTexture != nullptr) {
            totalBytes += texelCount * temporalMotionAndDepthBytesPerTexel;
        }
    }
    for (SDL_GPUTexture* historyTexture : historyColorTextures_) {
        if (historyTexture != nullptr) {
            totalBytes += texelCount * temporalHistoryBytesPerTexel;
        }
    }
    return totalBytes;
}

} // namespace derivean::render::temporalSuperResolution
