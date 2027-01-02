#include "epipolar-god-rays/service/EpipolarGodRaysRenderer.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "epipolar-god-rays/fn/AcquireEpipolarGodRaysPipelines.hpp"
#include "epipolar-god-rays/fn/BuildEpipolarGodRaysUniforms.hpp"
#include "epipolar-god-rays/fn/EpipolarGodRaysResourceHelpers.hpp"
#include "epipolar-god-rays/fn/RecordEpipolarGodRaysPasses.hpp"

#include <chrono>
#include <cstring>

namespace derivean::render::epipolarGodRays {

EpipolarGodRaysRenderer::~EpipolarGodRaysRenderer() {
    release();
}

bool EpipolarGodRaysRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (isInitialized()) {
        return true;
    }
    graphicsDevice_ = &graphicsDevice;
    device_ = graphicsDevice.deviceHandle();
    uploadRing_ = &graphicsDevice.unifiedMemoryUploadRing();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || uploadRing_ == nullptr || linearClampSampler_ == nullptr ||
        nearestClampSampler_ == nullptr) {
        release();
        return false;
    }

    pipelines_ = acquireEpipolarGodRaysPipelineSet(graphicsDevice);
    if (!pipelines_.isComplete() || !detail::createFixedEpipolarGodRaysResources(device_, resources_)) {
        release();
        return false;
    }
    telemetry_.textureAllocationCount = resources_.textureAllocationCount;
    telemetry_.totalEpipolarSampleCount = epipolarTotalSampleCount;
    return true;
}

void EpipolarGodRaysRenderer::release() noexcept {
    detail::releaseEpipolarGodRaysResources(device_, resources_);
    pipelines_ = {};
    graphicsDevice_ = nullptr;
    device_ = nullptr;
    uploadRing_ = nullptr;
    linearClampSampler_ = nullptr;
    nearestClampSampler_ = nullptr;
    telemetry_ = {};
    nextTelemetryRingSlotIndex_ = 0U;
    fallbackResourcesInitialized_ = false;
    fallbackResourcesPendingInitialization_ = false;
    hasPendingSubmission_ = false;
    hasPendingTelemetryRequest_ = false;
}

bool EpipolarGodRaysRenderer::recordPass(const EpipolarGodRaysPassInputs& inputs) noexcept {
    if (!isInitialized()) {
        return false;
    }
    EpipolarGodRaysUniforms epipolarUniforms{};
    if (!tryBuildEpipolarGodRaysUniforms(inputs, epipolarUniforms)) {
        resetFrameInactive();
        return true;
    }
    return recordPassWithUniforms(inputs, epipolarUniforms);
}

bool EpipolarGodRaysRenderer::recordPassWithUniforms(const EpipolarGodRaysPassInputs& inputs,
                                                     const EpipolarGodRaysUniforms& epipolarUniforms) noexcept {
    if (!isInitialized() || inputs.commandBuffer == nullptr) {
        return false;
    }
    pollCompletedReadbacks();

    if (!detail::ensureEpipolarTransientWorkBuffers(device_, resources_, inputs.externalSliceEndpointsBuffer,
                                                    inputs.externalRaymarchWorkListBuffer)) {
        return false;
    }

    if (!fallbackResourcesInitialized_ && !fallbackResourcesPendingInitialization_) {
        if (!detail::initializeFallbackResourcesOnGpu(uploadRing_, inputs.commandBuffer, resources_)) {
            return false;
        }
        fallbackResourcesPendingInitialization_ = true;
    }

    SDL_GPUGraphicsPipeline* activeCompositePipeline = nullptr;
    if (inputs.useLinearHdrPipeline) {
        activeCompositePipeline = pipelines_.compositeHdrPipeline;
    } else {
        const SDL_GPUTextureFormat resolvedColorFormat =
            inputs.destinationColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID
                ? inputs.destinationColorFormat
                : (graphicsDevice_ != nullptr ? graphicsDevice_->swapchainFormat()
                                              : pipelines_.compositeFallbackColorFormat);
        activeCompositePipeline =
            (resolvedColorFormat == pipelines_.compositeFallbackColorFormat)
                ? pipelines_.compositeSdrPipeline
                : ((graphicsDevice_ != nullptr && resolvedColorFormat != SDL_GPU_TEXTUREFORMAT_INVALID)
                       ? acquireEpipolarGodRaysCompositePipeline(
                             *graphicsDevice_, epipolarCompositePipelineCacheIdentifier, resolvedColorFormat)
                       : nullptr);
    }

    const auto encodeStarted = std::chrono::steady_clock::now();
    if (!detail::recordEpipolarGodRaysGpuPasses(uploadRing_, inputs, pipelines_, activeCompositePipeline, resources_,
                                                epipolarUniforms, linearClampSampler_, nearestClampSampler_)) {
        return false;
    }

    telemetry_.epipolarGodRaysPassMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - encodeStarted).count();
    telemetry_.epipolarGodRaysActive = true;
    telemetry_.textureAllocationCount = resources_.textureAllocationCount;
    telemetry_.totalEpipolarSampleCount = epipolarTotalSampleCount;
    hasPendingSubmission_ = true;
    hasPendingTelemetryRequest_ = inputs.enqueueAsyncTelemetryReadback;
    return true;
}

void EpipolarGodRaysRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && fallbackResourcesPendingInitialization_) {
        fallbackResourcesInitialized_ = true;
    }
    fallbackResourcesPendingInitialization_ = false;
    if (wasSubmitted && hasPendingSubmission_ && hasPendingTelemetryRequest_) {
        enqueueAsyncTelemetryReadback();
    }
    hasPendingSubmission_ = false;
    hasPendingTelemetryRequest_ = false;
}

void EpipolarGodRaysRenderer::applyCounterWordsToTelemetry(
    const std::array<std::uint32_t, epipolarCounterWordCount>& words) noexcept {
    telemetry_.raymarchedSampleCount = words[0U];
    telemetry_.discontinuitySampleCount = words[1U];
    telemetry_.totalEpipolarSampleCount = epipolarTotalSampleCount;
    telemetry_.epipolarRaymarchedSampleFraction =
        static_cast<double>(words[0U]) / static_cast<double>(epipolarTotalSampleCount);
}

void EpipolarGodRaysRenderer::harvestTelemetryReadbackSlot(EpipolarTelemetryReadbackSlot& slot) noexcept {
    if (device_ == nullptr || slot.downloadTransferBuffer == nullptr) {
        return;
    }
    if (const void* mapped = SDL_MapGPUTransferBuffer(device_, slot.downloadTransferBuffer, false); mapped != nullptr) {
        std::array<std::uint32_t, epipolarCounterWordCount> counterWords{};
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

void EpipolarGodRaysRenderer::pollCompletedReadbacks() noexcept {
    if (device_ == nullptr || !resources_.hasFixedResourcesComplete()) {
        return;
    }
    for (EpipolarTelemetryReadbackSlot& slot : resources_.telemetryRingSlots) {
        if (slot.inFlight && slot.pendingFence != nullptr && SDL_QueryGPUFence(device_, slot.pendingFence)) {
            harvestTelemetryReadbackSlot(slot);
        }
    }
}

void EpipolarGodRaysRenderer::enqueueAsyncTelemetryReadback() noexcept {
    if (device_ == nullptr || !resources_.hasFixedResourcesComplete()) {
        return;
    }
    pollCompletedReadbacks();
    EpipolarTelemetryReadbackSlot& targetSlot = resources_.telemetryRingSlots[nextTelemetryRingSlotIndex_];
    if (targetSlot.inFlight) {
        return;
    }
    SDL_GPUCommandBuffer* const downloadCommands = SDL_AcquireGPUCommandBuffer(device_);
    if (downloadCommands == nullptr) {
        return;
    }
    if (SDL_GPUCopyPass* const downloadCopyPass = SDL_BeginGPUCopyPass(downloadCommands); downloadCopyPass != nullptr) {
        const SDL_GPUBufferRegion counterSourceRegion{
            .buffer = resources_.epipolarIndirectDispatchAndCountersBuffer,
            .offset = 0U,
            .size = epipolarIndirectDispatchAndCountersBytes,
        };
        const SDL_GPUTransferBufferLocation transferDestination{
            .transfer_buffer = targetSlot.downloadTransferBuffer,
            .offset = 0U,
        };
        SDL_DownloadFromGPUBuffer(downloadCopyPass, &counterSourceRegion, &transferDestination);
        SDL_EndGPUCopyPass(downloadCopyPass);
        targetSlot.pendingFence = SDL_SubmitGPUCommandBufferAndAcquireFence(downloadCommands);
        targetSlot.inFlight = (targetSlot.pendingFence != nullptr);
        if (targetSlot.inFlight) {
            nextTelemetryRingSlotIndex_ = (nextTelemetryRingSlotIndex_ + 1U) % epipolarTelemetryRingSlotCount;
        }
    } else {
        SDL_CancelGPUCommandBuffer(downloadCommands);
    }
}

EpipolarGodRaysTelemetry EpipolarGodRaysRenderer::readbackTelemetrySynchronously() noexcept {
    if (device_ == nullptr || !resources_.hasFixedResourcesComplete()) {
        return telemetry_;
    }
    for (EpipolarTelemetryReadbackSlot& slot : resources_.telemetryRingSlots) {
        if (slot.inFlight && slot.pendingFence != nullptr) {
            SDL_WaitForGPUFences(device_, true, &slot.pendingFence, 1U);
            harvestTelemetryReadbackSlot(slot);
        }
    }
    return telemetry_;
}

} // namespace derivean::render::epipolarGodRays
