#pragma once

#include "unified-memory/constant/UnifiedMemoryConstants.hpp"
#include "unified-memory/schema/UnifiedMemoryArchitectureKind.hpp"
#include "unified-memory/schema/UnifiedMemoryCapabilities.hpp"
#include "unified-memory/schema/UnifiedMemoryQueuedUpload.hpp"
#include "unified-memory/schema/UnifiedMemoryUploadSlice.hpp"
#include "unified-memory/schema/UnifiedMemoryUploadTelemetry.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <chrono>
#include <cstdint>
#include <vector>

namespace derivean::render::unifiedMemory {

class UnifiedMemoryUploadRing;

// RAII coalesced CPU->GPU upload batch backed by UnifiedMemoryUploadRing.
// On Apple Silicon UMA (MTLStorageModeShared) and Windows ReBAR (DEVICE_LOCAL | HOST_VISIBLE / GPU Upload Heap),
// producers write directly into the active persistent frame-in-flight ring slot with zero intermediate staging
// allocations and flush all queued transfers in a single coalesced SDL_GPUCopyPass.
class UnifiedMemoryUploadBatch {
  public:
    UnifiedMemoryUploadBatch() = default;
    ~UnifiedMemoryUploadBatch();

    UnifiedMemoryUploadBatch(const UnifiedMemoryUploadBatch&) = delete;
    UnifiedMemoryUploadBatch& operator=(const UnifiedMemoryUploadBatch&) = delete;
    UnifiedMemoryUploadBatch(UnifiedMemoryUploadBatch&& other) noexcept;
    UnifiedMemoryUploadBatch& operator=(UnifiedMemoryUploadBatch&& other) noexcept;

    [[nodiscard]] bool isActive() const noexcept {
        return active_;
    }

    // Reserves an aligned writeable byte slice and queues an SDL_UploadToGPUBuffer transfer for flush().
    [[nodiscard]] void* reserveBufferUpload(
        SDL_GPUBuffer* destinationBuffer, std::uint32_t destinationOffsetBytes, std::uint32_t byteCount,
        bool cycleDestination = false,
        std::uint32_t alignmentBytes = unifiedMemoryBufferPlacementAlignmentBytes) noexcept;

    // Convenience helper copying contiguous source bytes into a reserved buffer upload slice.
    [[nodiscard]] bool queueBufferUploadCopy(
        SDL_GPUBuffer* destinationBuffer, std::uint32_t destinationOffsetBytes, const void* sourceDataPointer,
        std::uint32_t byteCount, bool cycleDestination = false,
        std::uint32_t alignmentBytes = unifiedMemoryBufferPlacementAlignmentBytes) noexcept;

    // Reserves a 512-byte aligned writeable byte slice and queues an SDL_UploadToGPUTexture transfer for flush().
    [[nodiscard]] void* reserveTextureUpload(SDL_GPUTexture* destinationTexture, std::uint32_t widthPixels,
                                             std::uint32_t heightPixels, std::uint32_t depthOrLayers,
                                             std::uint32_t byteCount, std::uint32_t mipLevel = 0U,
                                             std::uint32_t layer = 0U, std::uint32_t pixelsPerRow = 0U,
                                             std::uint32_t rowsPerLayer = 0U, bool cycleDestination = false) noexcept;

    // Unmaps active transfer memory and submits all queued transfers in one coalesced copy pass (or per-upload copy
    // passes when forced staged fallback is active).
    [[nodiscard]] bool flush(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    // Unmaps active transfer memory and records all queued transfers into a caller-owned active SDL_GPUCopyPass.
    [[nodiscard]] bool flushIntoCopyPass(SDL_GPUCopyPass* borrowedCopyPass) noexcept;

    // Discards all queued uploads and releases any temporary fallback transfer buffers without recording GPU work.
    void abort() noexcept;

  private:
    friend class UnifiedMemoryUploadRing;

    explicit UnifiedMemoryUploadBatch(UnifiedMemoryUploadRing* ring) noexcept;

    UnifiedMemoryUploadRing* ring_ = nullptr;
    std::chrono::steady_clock::time_point startedTimestamp_{};
    bool active_ = false;
};

// RAII owner for the triple-buffered unified-memory CPU->GPU upload ring attached to GraphicsDevice.
class UnifiedMemoryUploadRing {
  public:
    UnifiedMemoryUploadRing() = default;
    ~UnifiedMemoryUploadRing();

    UnifiedMemoryUploadRing(const UnifiedMemoryUploadRing&) = delete;
    UnifiedMemoryUploadRing& operator=(const UnifiedMemoryUploadRing&) = delete;

    [[nodiscard]] bool initialize(SDL_GPUDevice* gpuDevice, bool windowSwapchainPaced) noexcept;
    void shutdown() noexcept;

    [[nodiscard]] bool isInitialized() const noexcept {
        return gpuDevice_ != nullptr;
    }

    [[nodiscard]] const UnifiedMemoryCapabilities& capabilities() const noexcept {
        return capabilities_;
    }

    void setPathOverride(UnifiedMemoryPathOverride pathOverride) noexcept;

    [[nodiscard]] UnifiedMemoryPathOverride pathOverride() const noexcept {
        return pathOverride_;
    }

    [[nodiscard]] bool isUnifiedFastPathActive() const noexcept {
        return gpuDevice_ != nullptr && capabilities_.isZeroCopyFastPathCapable() &&
               pathOverride_ == UnifiedMemoryPathOverride::Automatic;
    }

    // Re-entrant per-frame epoch brackets advancing through the 3 frame-in-flight ring slots safely.
    void beginFrameUploadEpoch() noexcept;
    void finishFrameUploadSubmission(bool wasSubmitted, SDL_GPUFence* ownedCompletionFence = nullptr) noexcept;
    void markActiveSlotSubmittedWithoutFence() noexcept;

    [[nodiscard]] bool isWindowSwapchainPaced() const noexcept {
        return windowSwapchainPaced_;
    }

    [[nodiscard]] std::uint32_t activeFrameEpochDepth() const noexcept {
        return activeFrameEpochDepth_;
    }

    [[nodiscard]] std::uint32_t activeSlotCursorBytes() const noexcept {
        return slots_[activeSlotIndex_].cursorBytes;
    }

    [[nodiscard]] std::size_t pendingRetiredTransferBufferCount() const noexcept;

    [[nodiscard]] std::uint64_t unfencedGpuIdleWaitCount() const noexcept {
        return unfencedGpuIdleWaitCount_;
    }

    // Begins a coalesced upload batch writing directly into the current slot's shared memory (or staged fallback).
    [[nodiscard]] UnifiedMemoryUploadBatch beginBatch() noexcept;

    // Single-buffer convenience upload routed through the unified upload ring or staged fallback.
    [[nodiscard]] bool uploadBuffer(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUBuffer* destinationBuffer,
                                    std::uint32_t destinationOffsetBytes, const void* sourceDataPointer,
                                    std::uint32_t byteCount, bool cycleDestination = false,
                                    SDL_GPUCopyPass* borrowedCopyPass = nullptr) noexcept;

    // Records an elided identical read-only GPU buffer upload (zero bytes copied, zero copy pass emitted).
    void recordElidedIdenticalBufferUpload(std::uint32_t byteCount) noexcept;

    // Records direct zero-copy staging bytes saved when callers pack straight into unified memory without a CPU copy.
    void recordDirectStagingBytesSaved(std::uint32_t byteCount) noexcept;

    [[nodiscard]] UnifiedMemoryUploadTelemetry lastCompletedFrameTelemetry() const noexcept {
        return lastCompletedFrameTelemetry_;
    }

    [[nodiscard]] UnifiedMemoryUploadTelemetry currentFrameTelemetry() const noexcept;

    [[nodiscard]] std::uint64_t allocatedGpuBytes() const noexcept {
        return totalRingAllocatedGpuBytes_;
    }

  private:
    friend class UnifiedMemoryUploadBatch;

    [[nodiscard]] bool allocateInitialRingSlots() noexcept;
    [[nodiscard]] bool ensureSlotMappedForUnifiedWrite(UnifiedMemoryFrameRingSlot& slot) noexcept;
    void unmapSlotIfMapped(UnifiedMemoryFrameRingSlot& slot) noexcept;
    void unmapActiveBatchTransferBuffers() noexcept;
    void releaseSlotRetiredBuffers(UnifiedMemoryFrameRingSlot& slot) noexcept;
    void waitForSlotIdleBeforeReuse(UnifiedMemoryFrameRingSlot& slot) noexcept;
    [[nodiscard]] UnifiedMemoryUploadSlice reserveSliceInternal(std::uint32_t byteCount,
                                                                std::uint32_t alignmentBytes) noexcept;
    [[nodiscard]] bool growSlotTransferBuffer(UnifiedMemoryFrameRingSlot& slot, std::uint32_t minimumBytes) noexcept;
    void finalizeBatchExecution(bool succeeded, std::chrono::steady_clock::time_point startedTimestamp) noexcept;
    void releaseTemporaryStagedBuffers() noexcept;

    SDL_GPUDevice* gpuDevice_ = nullptr;
    bool windowSwapchainPaced_ = false;
    UnifiedMemoryCapabilities capabilities_{};
    UnifiedMemoryPathOverride pathOverride_ = UnifiedMemoryPathOverride::Automatic;

    std::array<UnifiedMemoryFrameRingSlot, unifiedMemoryFrameSlotCount> slots_{};
    std::uint32_t activeSlotIndex_ = 0U;
    std::uint32_t activeFrameEpochDepth_ = 0U;
    bool activeSlotTouchedInEpoch_ = false;
    bool batchOpen_ = false;
    bool hasMappedTemporaryBuffers_ = false;
    std::uint8_t* activeTemporaryMappedPointer_ = nullptr;
    std::uint32_t activeTemporaryCapacityBytes_ = 0U;
    std::uint32_t activeTemporaryCursorBytes_ = 0U;

    std::vector<QueuedUnifiedBufferUpload> pendingBufferCopies_{};
    std::vector<QueuedUnifiedTextureUpload> pendingTextureCopies_{};
    std::vector<SDL_GPUTransferBuffer*> temporaryStagedBuffers_{};

    std::uint64_t totalRingAllocatedGpuBytes_ = 0ULL;
    std::uint32_t totalTransferBufferAllocationsSinceInitialization_ = 0U;
    std::uint64_t completedFrameCount_ = 0ULL;
    std::uint64_t unfencedGpuIdleWaitCount_ = 0ULL;
    UnifiedMemoryUploadTelemetry activeFrameTelemetry_{};
    UnifiedMemoryUploadTelemetry lastCompletedFrameTelemetry_{};
};

// Thread-safe lookup allowing low-level SDL_GPUDevice* upload helpers to share the GraphicsDevice upload ring.
[[nodiscard]] UnifiedMemoryUploadRing* findUnifiedMemoryUploadRingForDevice(SDL_GPUDevice* gpuDevice) noexcept;

} // namespace derivean::render::unifiedMemory
