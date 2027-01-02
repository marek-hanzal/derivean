// Cohesion note (389 lines): single owner for UnifiedMemoryUploadBatch RAII recording, persistent ring slice
// reservation/growth, idempotent unmapping, coalesced UMA/ReBAR single-copy-pass flush, and slabbed staged fallback.
// Credits: Apple Inc. (Metal Resource Storage Modes), Khronos Group (Vulkan Resizable BAR), SDL3 GPU API
// (docs/credits.md).
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"

#include "unified-memory/fn/UnifiedMemoryAlignmentHelpers.hpp"

#include <algorithm>
#include <cstring>
#include <utility>

namespace derivean::render::unifiedMemory {
namespace {

void encodeQueuedBufferUpload(SDL_GPUCopyPass* copyPass, const QueuedUnifiedBufferUpload& upload,
                              UnifiedMemoryUploadTelemetry& telemetryInOut) noexcept {
    const SDL_GPUTransferBufferLocation sourceLocation{upload.sourceTransferBuffer, upload.sourceOffsetBytes};
    const SDL_GPUBufferRegion destinationRegion{upload.destinationBuffer, upload.destinationOffsetBytes,
                                                upload.byteCount};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, upload.cycleDestination);
    telemetryInOut.copyPassBytesExecutedThisFrame += static_cast<std::uint64_t>(upload.byteCount);
}

void encodeQueuedTextureUpload(SDL_GPUCopyPass* copyPass, const QueuedUnifiedTextureUpload& upload,
                               UnifiedMemoryUploadTelemetry& telemetryInOut) noexcept {
    const SDL_GPUTextureTransferInfo transferSource{upload.sourceTransferBuffer, upload.sourceOffsetBytes,
                                                    upload.pixelsPerRow, upload.rowsPerLayer};
    const SDL_GPUTextureRegion destinationRegion{upload.destinationTexture, upload.mipLevel,     upload.layer,
                                                 upload.destinationX,       upload.destinationY, upload.destinationZ,
                                                 upload.widthPixels,        upload.heightPixels, upload.depthOrLayers};
    SDL_UploadToGPUTexture(copyPass, &transferSource, &destinationRegion, upload.cycleDestination);
    telemetryInOut.copyPassBytesExecutedThisFrame += static_cast<std::uint64_t>(upload.byteCount);
}

} // namespace

UnifiedMemoryUploadBatch::UnifiedMemoryUploadBatch(UnifiedMemoryUploadRing* ring) noexcept
    : ring_(ring), startedTimestamp_(std::chrono::steady_clock::now()), active_(ring != nullptr) {
}

UnifiedMemoryUploadBatch::~UnifiedMemoryUploadBatch() {
    if (active_) {
        abort();
    }
}

UnifiedMemoryUploadBatch::UnifiedMemoryUploadBatch(UnifiedMemoryUploadBatch&& other) noexcept
    : ring_(std::exchange(other.ring_, nullptr)), startedTimestamp_(other.startedTimestamp_),
      active_(std::exchange(other.active_, false)) {
}

UnifiedMemoryUploadBatch& UnifiedMemoryUploadBatch::operator=(UnifiedMemoryUploadBatch&& other) noexcept {
    if (this != &other) {
        if (active_) {
            abort();
        }
        ring_ = std::exchange(other.ring_, nullptr);
        startedTimestamp_ = other.startedTimestamp_;
        active_ = std::exchange(other.active_, false);
    }
    return *this;
}

UnifiedMemoryUploadBatch UnifiedMemoryUploadRing::beginBatch() noexcept {
    if (gpuDevice_ == nullptr || batchOpen_) {
        return {};
    }
    pendingBufferCopies_.clear();
    pendingTextureCopies_.clear();
    temporaryStagedBuffers_.clear();
    hasMappedTemporaryBuffers_ = false;
    activeTemporaryMappedPointer_ = nullptr;
    activeTemporaryCapacityBytes_ = 0U;
    activeTemporaryCursorBytes_ = 0U;
    batchOpen_ = true;
    return UnifiedMemoryUploadBatch(this);
}

bool UnifiedMemoryUploadRing::ensureSlotMappedForUnifiedWrite(UnifiedMemoryFrameRingSlot& slot) noexcept {
    if (slot.mappedBasePointer != nullptr) {
        return true;
    }
    if (slot.transferBuffer == nullptr) {
        return false;
    }
    void* const mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, slot.transferBuffer, false);
    if (mappedPointer == nullptr) {
        return false;
    }
    slot.mappedBasePointer = static_cast<std::uint8_t*>(mappedPointer);
    ++activeFrameTelemetry_.mapTransferBufferCallsThisFrame;
    return true;
}

bool UnifiedMemoryUploadRing::growSlotTransferBuffer(UnifiedMemoryFrameRingSlot& slot,
                                                     std::uint32_t minimumBytes) noexcept {
    const std::uint32_t targetCapacityBytes = computeRequiredRingSlotCapacityBytes(slot.capacityBytes, minimumBytes);
    if (targetCapacityBytes == 0U) {
        return false;
    }
    unmapSlotIfMapped(slot);
    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, targetCapacityBytes,
                                                              0U};
    SDL_GPUTransferBuffer* const replacementBuffer = SDL_CreateGPUTransferBuffer(gpuDevice_, &transferDescription);
    if (replacementBuffer == nullptr) {
        return false;
    }
    if (slot.transferBuffer != nullptr) {
        try {
            slot.retiredTransferBuffers.push_back(slot.transferBuffer);
        } catch (...) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice_, replacementBuffer);
            return false;
        }
        totalRingAllocatedGpuBytes_ -=
            std::min(totalRingAllocatedGpuBytes_, static_cast<std::uint64_t>(slot.capacityBytes));
    }
    slot.transferBuffer = replacementBuffer;
    slot.capacityBytes = targetCapacityBytes;
    slot.cursorBytes = 0U;
    totalRingAllocatedGpuBytes_ += static_cast<std::uint64_t>(targetCapacityBytes);
    ++totalTransferBufferAllocationsSinceInitialization_;
    if (completedFrameCount_ >= unifiedMemoryFrameSlotCount) {
        ++activeFrameTelemetry_.steadyStateTransferBufferAllocations;
    }
    return true;
}

UnifiedMemoryUploadSlice UnifiedMemoryUploadRing::reserveSliceInternal(std::uint32_t byteCount,
                                                                       std::uint32_t alignmentBytes) noexcept {
    if (gpuDevice_ == nullptr || byteCount == 0U) {
        return {};
    }
    if (isUnifiedFastPathActive()) {
        UnifiedMemoryFrameRingSlot& slot = slots_[activeSlotIndex_];
        std::uint32_t alignedOffsetBytes = 0U;
        const bool alignmentValid = tryAlignUpBytes(slot.cursorBytes, alignmentBytes, alignedOffsetBytes);
        if (!alignmentValid || !fitsWithinRingSlotCapacity(alignedOffsetBytes, byteCount, slot.capacityBytes)) {
            const std::uint32_t growthFloorBytes = slot.capacityBytes < (unifiedMemoryMaximumSlotCapacityBytes / 2U)
                                                       ? (slot.capacityBytes * 2U)
                                                       : unifiedMemoryMaximumSlotCapacityBytes;
            if (growSlotTransferBuffer(slot, std::max(byteCount, growthFloorBytes))) {
                alignedOffsetBytes = 0U;
            }
        }
        if (slot.transferBuffer != nullptr &&
            fitsWithinRingSlotCapacity(alignedOffsetBytes, byteCount, slot.capacityBytes) &&
            ensureSlotMappedForUnifiedWrite(slot)) {
            slot.cursorBytes = alignedOffsetBytes + byteCount;
            activeSlotTouchedInEpoch_ = true;
            activeFrameTelemetry_.zeroCopyBytesPerFrame += static_cast<std::uint64_t>(byteCount);
            return UnifiedMemoryUploadSlice{slot.mappedBasePointer + alignedOffsetBytes,
                                            slot.transferBuffer,
                                            alignedOffsetBytes,
                                            byteCount,
                                            activeSlotIndex_,
                                            true,
                                            false};
        }
    }

    if (!temporaryStagedBuffers_.empty() && activeTemporaryMappedPointer_ != nullptr) {
        std::uint32_t alignedTemporaryOffset = 0U;
        if (tryAlignUpBytes(activeTemporaryCursorBytes_, alignmentBytes, alignedTemporaryOffset) &&
            fitsWithinRingSlotCapacity(alignedTemporaryOffset, byteCount, activeTemporaryCapacityBytes_)) {
            activeTemporaryCursorBytes_ = alignedTemporaryOffset + byteCount;
            return UnifiedMemoryUploadSlice{activeTemporaryMappedPointer_ + alignedTemporaryOffset,
                                            temporaryStagedBuffers_.back(),
                                            alignedTemporaryOffset,
                                            byteCount,
                                            activeSlotIndex_,
                                            false,
                                            true};
        }
    }

    constexpr std::uint32_t minimumTemporarySlabBytes = 64U * 1024U;
    const std::uint32_t temporarySlabBytes = std::max(byteCount, minimumTemporarySlabBytes);
    const SDL_GPUTransferBufferCreateInfo stagedDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, temporarySlabBytes, 0U};
    SDL_GPUTransferBuffer* const temporaryBuffer = SDL_CreateGPUTransferBuffer(gpuDevice_, &stagedDescription);
    if (temporaryBuffer == nullptr) {
        return {};
    }
    ++totalTransferBufferAllocationsSinceInitialization_;
    ++activeFrameTelemetry_.stagedFallbackTransferBufferAllocationsThisFrame;
    if (completedFrameCount_ >= unifiedMemoryFrameSlotCount) {
        ++activeFrameTelemetry_.steadyStateTransferBufferAllocations;
    }
    void* const mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, temporaryBuffer, false);
    if (mappedPointer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, temporaryBuffer);
        return {};
    }
    ++activeFrameTelemetry_.mapTransferBufferCallsThisFrame;
    try {
        temporaryStagedBuffers_.push_back(temporaryBuffer);
    } catch (...) {
        SDL_UnmapGPUTransferBuffer(gpuDevice_, temporaryBuffer);
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, temporaryBuffer);
        return {};
    }
    hasMappedTemporaryBuffers_ = true;
    activeTemporaryMappedPointer_ = static_cast<std::uint8_t*>(mappedPointer);
    activeTemporaryCapacityBytes_ = temporarySlabBytes;
    activeTemporaryCursorBytes_ = byteCount;
    return UnifiedMemoryUploadSlice{mappedPointer, temporaryBuffer, 0U, byteCount, activeSlotIndex_, false, true};
}

void UnifiedMemoryUploadRing::releaseTemporaryStagedBuffers() noexcept {
    if (gpuDevice_ != nullptr) {
        for (SDL_GPUTransferBuffer* temporaryBuffer : temporaryStagedBuffers_) {
            if (temporaryBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(gpuDevice_, temporaryBuffer);
            }
        }
    }
    temporaryStagedBuffers_.clear();
    hasMappedTemporaryBuffers_ = false;
    activeTemporaryMappedPointer_ = nullptr;
    activeTemporaryCapacityBytes_ = 0U;
    activeTemporaryCursorBytes_ = 0U;
}

void UnifiedMemoryUploadRing::finalizeBatchExecution(bool succeeded,
                                                     std::chrono::steady_clock::time_point startedTimestamp) noexcept {
    if (succeeded) {
        activeFrameTelemetry_.cpuUploadMicrosecondsThisFrame +=
            std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - startedTimestamp).count();
        if (activeFrameEpochDepth_ == 0U && activeSlotTouchedInEpoch_) {
            slots_[activeSlotIndex_].submittedWithoutFence = true;
        }
    }
    pendingBufferCopies_.clear();
    pendingTextureCopies_.clear();
    releaseTemporaryStagedBuffers();
    batchOpen_ = false;
}

void* UnifiedMemoryUploadBatch::reserveBufferUpload(SDL_GPUBuffer* destinationBuffer,
                                                    std::uint32_t destinationOffsetBytes, std::uint32_t byteCount,
                                                    bool cycleDestination, std::uint32_t alignmentBytes) noexcept {
    if (!active_ || ring_ == nullptr || destinationBuffer == nullptr || byteCount == 0U) {
        return nullptr;
    }
    const UnifiedMemoryUploadSlice slice = ring_->reserveSliceInternal(byteCount, alignmentBytes);
    if (!slice.isValid()) {
        return nullptr;
    }
    try {
        ring_->pendingBufferCopies_.push_back(QueuedUnifiedBufferUpload{
            slice.transferBuffer, slice.offsetBytes, destinationBuffer, destinationOffsetBytes, byteCount,
            cycleDestination, slice.ownsTemporaryTransferBuffer});
    } catch (...) {
        return nullptr;
    }
    return slice.mappedWritePointer;
}

bool UnifiedMemoryUploadBatch::queueBufferUploadCopy(SDL_GPUBuffer* destinationBuffer,
                                                     std::uint32_t destinationOffsetBytes,
                                                     const void* sourceDataPointer, std::uint32_t byteCount,
                                                     bool cycleDestination, std::uint32_t alignmentBytes) noexcept {
    if (byteCount == 0U) {
        return true;
    }
    if (sourceDataPointer == nullptr) {
        return false;
    }
    void* const destinationWritePointer =
        reserveBufferUpload(destinationBuffer, destinationOffsetBytes, byteCount, cycleDestination, alignmentBytes);
    if (destinationWritePointer == nullptr) {
        return false;
    }
    std::memcpy(destinationWritePointer, sourceDataPointer, byteCount);
    return true;
}

void* UnifiedMemoryUploadBatch::reserveTextureUpload(SDL_GPUTexture* destinationTexture, std::uint32_t widthPixels,
                                                     std::uint32_t heightPixels, std::uint32_t depthOrLayers,
                                                     std::uint32_t byteCount, std::uint32_t mipLevel,
                                                     std::uint32_t layer, std::uint32_t pixelsPerRow,
                                                     std::uint32_t rowsPerLayer, bool cycleDestination) noexcept {
    if (!active_ || ring_ == nullptr || destinationTexture == nullptr || widthPixels == 0U || heightPixels == 0U ||
        depthOrLayers == 0U || byteCount == 0U) {
        return nullptr;
    }
    const UnifiedMemoryUploadSlice slice =
        ring_->reserveSliceInternal(byteCount, unifiedMemoryTexturePlacementAlignmentBytes);
    if (!slice.isValid()) {
        return nullptr;
    }
    try {
        ring_->pendingTextureCopies_.push_back(QueuedUnifiedTextureUpload{
            slice.transferBuffer, slice.offsetBytes, pixelsPerRow != 0U ? pixelsPerRow : widthPixels,
            rowsPerLayer != 0U ? rowsPerLayer : heightPixels, destinationTexture, mipLevel, layer, 0U, 0U, 0U,
            widthPixels, heightPixels, depthOrLayers, byteCount, cycleDestination, slice.ownsTemporaryTransferBuffer});
    } catch (...) {
        return nullptr;
    }
    return slice.mappedWritePointer;
}

bool UnifiedMemoryUploadBatch::flushIntoCopyPass(SDL_GPUCopyPass* borrowedCopyPass) noexcept {
    if (!active_ || ring_ == nullptr) {
        return false;
    }
    active_ = false;
    ring_->unmapActiveBatchTransferBuffers();
    const std::size_t totalOperations = ring_->pendingBufferCopies_.size() + ring_->pendingTextureCopies_.size();
    if (totalOperations == 0U) {
        ring_->finalizeBatchExecution(true, startedTimestamp_);
        return true;
    }
    if (borrowedCopyPass == nullptr) {
        ring_->finalizeBatchExecution(false, startedTimestamp_);
        return false;
    }
    for (const QueuedUnifiedBufferUpload& upload : ring_->pendingBufferCopies_) {
        encodeQueuedBufferUpload(borrowedCopyPass, upload, ring_->activeFrameTelemetry_);
    }
    for (const QueuedUnifiedTextureUpload& upload : ring_->pendingTextureCopies_) {
        encodeQueuedTextureUpload(borrowedCopyPass, upload, ring_->activeFrameTelemetry_);
    }
    ring_->activeFrameTelemetry_.coalescedUploadOperationsThisFrame += static_cast<std::uint32_t>(totalOperations);
    if (ring_->isUnifiedFastPathActive() && totalOperations > 1U) {
        ring_->activeFrameTelemetry_.coalescedCopyPassesSavedThisFrame +=
            static_cast<std::uint32_t>(totalOperations - 1U);
    }
    ring_->finalizeBatchExecution(true, startedTimestamp_);
    return true;
}

bool UnifiedMemoryUploadBatch::flush(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (!active_ || ring_ == nullptr) {
        return false;
    }
    ring_->unmapActiveBatchTransferBuffers();
    const std::size_t totalOperations = ring_->pendingBufferCopies_.size() + ring_->pendingTextureCopies_.size();
    if (totalOperations == 0U) {
        active_ = false;
        ring_->finalizeBatchExecution(true, startedTimestamp_);
        return true;
    }
    if (commandBuffer == nullptr) {
        active_ = false;
        ring_->finalizeBatchExecution(false, startedTimestamp_);
        return false;
    }
    SDL_GPUCopyPass* const copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        active_ = false;
        ring_->finalizeBatchExecution(false, startedTimestamp_);
        return false;
    }
    ++ring_->activeFrameTelemetry_.copyPassCountThisFrame;
    const bool flushed = flushIntoCopyPass(copyPass);
    SDL_EndGPUCopyPass(copyPass);
    return flushed;
}

void UnifiedMemoryUploadBatch::abort() noexcept {
    if (!active_ || ring_ == nullptr) {
        return;
    }
    active_ = false;
    ring_->unmapActiveBatchTransferBuffers();
    ring_->finalizeBatchExecution(false, startedTimestamp_);
}

bool UnifiedMemoryUploadRing::uploadBuffer(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* destinationBuffer,
                                           std::uint32_t destinationOffsetBytes, const void* sourceDataPointer,
                                           std::uint32_t byteCount, bool cycleDestination,
                                           SDL_GPUCopyPass* borrowedCopyPass) noexcept {
    if (byteCount == 0U) {
        return true;
    }
    if (gpuDevice_ == nullptr || destinationBuffer == nullptr || sourceDataPointer == nullptr) {
        return false;
    }
    UnifiedMemoryUploadBatch batch = beginBatch();
    if (!batch.isActive() || !batch.queueBufferUploadCopy(destinationBuffer, destinationOffsetBytes, sourceDataPointer,
                                                          byteCount, cycleDestination)) {
        return false;
    }
    return borrowedCopyPass != nullptr ? batch.flushIntoCopyPass(borrowedCopyPass) : batch.flush(commandBuffer);
}

} // namespace derivean::render::unifiedMemory
