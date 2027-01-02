// Cohesion note (386 lines): single lifecycle owner for UnifiedMemoryUploadRing — thread-safe device registry,
// hardware capability probing, triple-buffered frame-in-flight slot allocation/rotation, fence synchronization,
// and per-frame telemetry tracking.
// Credits: Apple Inc. (Metal Best Practices Guide - Resource Storage Modes & Triple Buffering), Khronos Group
// (Vulkan Resizable BAR), Microsoft Direct3D 12 GPU Upload Heap, SDL3 GPU API (docs/credits.md).
#include "unified-memory/service/UnifiedMemoryUploadRing.hpp"

#include "unified-memory/fn/DetectUnifiedMemoryCapabilities.hpp"
#include "unified-memory/fn/UnifiedMemoryAlignmentHelpers.hpp"

#include <algorithm>
#include <mutex>
#include <utility>
#include <vector>

namespace derivean::render::unifiedMemory {
namespace {

std::mutex deviceRingRegistryMutex;
std::vector<std::pair<SDL_GPUDevice*, UnifiedMemoryUploadRing*>> deviceRingRegistry;

[[nodiscard]] bool registerDeviceUploadRing(SDL_GPUDevice* gpuDevice, UnifiedMemoryUploadRing* ring) noexcept {
    if (gpuDevice == nullptr || ring == nullptr) {
        return false;
    }
    const std::scoped_lock lock(deviceRingRegistryMutex);
    for (auto& entry : deviceRingRegistry) {
        if (entry.first == gpuDevice) {
            entry.second = ring;
            return true;
        }
    }
    try {
        deviceRingRegistry.emplace_back(gpuDevice, ring);
        return true;
    } catch (...) {
        return false;
    }
}

void unregisterDeviceUploadRing(SDL_GPUDevice* gpuDevice, const UnifiedMemoryUploadRing* ring) noexcept {
    if (gpuDevice == nullptr) {
        return;
    }
    const std::scoped_lock lock(deviceRingRegistryMutex);
    std::erase_if(deviceRingRegistry, [&](const auto& entry) noexcept {
        return entry.first == gpuDevice && entry.second == ring;
    });
}

} // namespace

UnifiedMemoryUploadRing* findUnifiedMemoryUploadRingForDevice(SDL_GPUDevice* gpuDevice) noexcept {
    if (gpuDevice == nullptr) {
        return nullptr;
    }
    const std::scoped_lock lock(deviceRingRegistryMutex);
    for (const auto& entry : deviceRingRegistry) {
        if (entry.first == gpuDevice) {
            return entry.second;
        }
    }
    return nullptr;
}

UnifiedMemoryUploadRing::~UnifiedMemoryUploadRing() {
    shutdown();
}

bool UnifiedMemoryUploadRing::initialize(SDL_GPUDevice* gpuDevice, bool windowSwapchainPaced) noexcept {
    if (gpuDevice_ != nullptr) {
        return true;
    }
    if (gpuDevice == nullptr) {
        return false;
    }
    gpuDevice_ = gpuDevice;
    windowSwapchainPaced_ = windowSwapchainPaced;
    capabilities_ = detectUnifiedMemoryCapabilities(gpuDevice_);
    pathOverride_ = UnifiedMemoryPathOverride::Automatic;
    activeSlotIndex_ = 0U;
    activeFrameEpochDepth_ = 0U;
    activeSlotTouchedInEpoch_ = false;
    batchOpen_ = false;
    totalRingAllocatedGpuBytes_ = 0ULL;
    totalTransferBufferAllocationsSinceInitialization_ = 0U;
    completedFrameCount_ = 0ULL;
    unfencedGpuIdleWaitCount_ = 0ULL;
    activeFrameTelemetry_ = {};
    lastCompletedFrameTelemetry_ = {};

    try {
        pendingBufferCopies_.reserve(unifiedMemoryInitialBatchBufferCommandCapacity);
        pendingTextureCopies_.reserve(unifiedMemoryInitialBatchTextureCommandCapacity);
        temporaryStagedBuffers_.reserve(16U);
    } catch (...) {
        gpuDevice_ = nullptr;
        return false;
    }

    if (capabilities_.isZeroCopyFastPathCapable()) {
        if (!allocateInitialRingSlots()) {
            // Fall back safely to staged copy transfers if persistent ring allocation fails under memory pressure.
            capabilities_.persistentRingSupported = false;
        }
    }

    activeFrameTelemetry_.unifiedMemoryActive = isUnifiedFastPathActive();
    activeFrameTelemetry_.forcedStagedFallbackActive =
        (pathOverride_ == UnifiedMemoryPathOverride::ForceStagedFallback);
    activeFrameTelemetry_.totalTransferBufferAllocationsSinceInitialization =
        totalTransferBufferAllocationsSinceInitialization_;
    activeFrameTelemetry_.totalRingAllocatedGpuBytes = totalRingAllocatedGpuBytes_;
    lastCompletedFrameTelemetry_ = activeFrameTelemetry_;

    static_cast<void>(registerDeviceUploadRing(gpuDevice_, this));
    return true;
}

void UnifiedMemoryUploadRing::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    unregisterDeviceUploadRing(gpuDevice_, this);
    unmapActiveBatchTransferBuffers();
    releaseTemporaryStagedBuffers();
    pendingBufferCopies_.clear();
    pendingTextureCopies_.clear();
    batchOpen_ = false;
    hasMappedTemporaryBuffers_ = false;
    activeTemporaryMappedPointer_ = nullptr;
    activeTemporaryCapacityBytes_ = 0U;
    activeTemporaryCursorBytes_ = 0U;

    for (UnifiedMemoryFrameRingSlot& slot : slots_) {
        unmapSlotIfMapped(slot);
        if (slot.completionFence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice_, slot.completionFence);
            slot.completionFence = nullptr;
        }
        releaseSlotRetiredBuffers(slot);
        if (slot.transferBuffer != nullptr) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice_, slot.transferBuffer);
            slot.transferBuffer = nullptr;
        }
        slot.capacityBytes = 0U;
        slot.cursorBytes = 0U;
        slot.submittedWithoutFence = false;
    }
    gpuDevice_ = nullptr;
    windowSwapchainPaced_ = false;
    capabilities_ = {};
    pathOverride_ = UnifiedMemoryPathOverride::Automatic;
    activeSlotIndex_ = 0U;
    activeFrameEpochDepth_ = 0U;
    activeSlotTouchedInEpoch_ = false;
    totalRingAllocatedGpuBytes_ = 0ULL;
    totalTransferBufferAllocationsSinceInitialization_ = 0U;
    completedFrameCount_ = 0ULL;
    unfencedGpuIdleWaitCount_ = 0ULL;
    activeFrameTelemetry_ = {};
    lastCompletedFrameTelemetry_ = {};
}

void UnifiedMemoryUploadRing::setPathOverride(UnifiedMemoryPathOverride pathOverride) noexcept {
    pathOverride_ = pathOverride;
    activeFrameTelemetry_.unifiedMemoryActive = isUnifiedFastPathActive();
    activeFrameTelemetry_.forcedStagedFallbackActive =
        (pathOverride_ == UnifiedMemoryPathOverride::ForceStagedFallback);
}

bool UnifiedMemoryUploadRing::allocateInitialRingSlots() noexcept {
    for (UnifiedMemoryFrameRingSlot& slot : slots_) {
        const SDL_GPUTransferBufferCreateInfo transferDescription{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
            .size = unifiedMemoryInitialSlotCapacityBytes,
            .props = 0U,
        };
        slot.transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice_, &transferDescription);
        if (slot.transferBuffer == nullptr) {
            for (UnifiedMemoryFrameRingSlot& cleanupSlot : slots_) {
                if (cleanupSlot.transferBuffer != nullptr) {
                    SDL_ReleaseGPUTransferBuffer(gpuDevice_, cleanupSlot.transferBuffer);
                    cleanupSlot.transferBuffer = nullptr;
                }
                cleanupSlot.capacityBytes = 0U;
            }
            totalRingAllocatedGpuBytes_ = 0ULL;
            return false;
        }
        slot.capacityBytes = unifiedMemoryInitialSlotCapacityBytes;
        slot.cursorBytes = 0U;
        slot.mappedBasePointer = nullptr;
        slot.completionFence = nullptr;
        slot.submittedWithoutFence = false;
        totalRingAllocatedGpuBytes_ += static_cast<std::uint64_t>(unifiedMemoryInitialSlotCapacityBytes);
        ++totalTransferBufferAllocationsSinceInitialization_;
    }
    return true;
}

void UnifiedMemoryUploadRing::unmapSlotIfMapped(UnifiedMemoryFrameRingSlot& slot) noexcept {
    if (gpuDevice_ != nullptr && slot.transferBuffer != nullptr && slot.mappedBasePointer != nullptr) {
        SDL_UnmapGPUTransferBuffer(gpuDevice_, slot.transferBuffer);
        slot.mappedBasePointer = nullptr;
    }
}

void UnifiedMemoryUploadRing::unmapActiveBatchTransferBuffers() noexcept {
    unmapSlotIfMapped(slots_[activeSlotIndex_]);
    if (gpuDevice_ != nullptr && hasMappedTemporaryBuffers_) {
        for (SDL_GPUTransferBuffer* temporaryBuffer : temporaryStagedBuffers_) {
            if (temporaryBuffer != nullptr) {
                SDL_UnmapGPUTransferBuffer(gpuDevice_, temporaryBuffer);
            }
        }
        hasMappedTemporaryBuffers_ = false;
        activeTemporaryMappedPointer_ = nullptr;
    }
}

void UnifiedMemoryUploadRing::releaseSlotRetiredBuffers(UnifiedMemoryFrameRingSlot& slot) noexcept {
    if (gpuDevice_ != nullptr) {
        for (SDL_GPUTransferBuffer* retiredBuffer : slot.retiredTransferBuffers) {
            if (retiredBuffer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(gpuDevice_, retiredBuffer);
            }
        }
    }
    slot.retiredTransferBuffers.clear();
}

void UnifiedMemoryUploadRing::waitForSlotIdleBeforeReuse(UnifiedMemoryFrameRingSlot& slot) noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    if (slot.submittedWithoutFence) {
        // Without a real completion fence, always wait for GPU idle before reusing the transfer buffer with
        // cycle = false or releasing retired buffers, regardless of window swapchain pacing.
        static_cast<void>(SDL_WaitForGPUIdle(gpuDevice_));
        ++unfencedGpuIdleWaitCount_;
        for (UnifiedMemoryFrameRingSlot& allSlot : slots_) {
            if (allSlot.completionFence != nullptr) {
                SDL_ReleaseGPUFence(gpuDevice_, allSlot.completionFence);
                allSlot.completionFence = nullptr;
            }
            allSlot.submittedWithoutFence = false;
            releaseSlotRetiredBuffers(allSlot);
        }
        return;
    }
    if (slot.completionFence != nullptr) {
        if (!SDL_QueryGPUFence(gpuDevice_, slot.completionFence)) {
            static_cast<void>(SDL_WaitForGPUFences(gpuDevice_, true, &slot.completionFence, 1U));
        }
        SDL_ReleaseGPUFence(gpuDevice_, slot.completionFence);
        slot.completionFence = nullptr;
        slot.submittedWithoutFence = false;
        releaseSlotRetiredBuffers(slot);
        return;
    }
    releaseSlotRetiredBuffers(slot);
}

void UnifiedMemoryUploadRing::beginFrameUploadEpoch() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    ++activeFrameEpochDepth_;
    if (activeFrameEpochDepth_ > 1U) {
        return;
    }
    if (completedFrameCount_ > 0U || activeSlotTouchedInEpoch_) {
        activeSlotIndex_ = (activeSlotIndex_ + 1U) % unifiedMemoryFrameSlotCount;
    }
    UnifiedMemoryFrameRingSlot& slot = slots_[activeSlotIndex_];
    unmapSlotIfMapped(slot);
    waitForSlotIdleBeforeReuse(slot);
    slot.cursorBytes = 0U;
    activeSlotTouchedInEpoch_ = false;

    activeFrameTelemetry_ = UnifiedMemoryUploadTelemetry{
        .unifiedMemoryActive = isUnifiedFastPathActive(),
        .forcedStagedFallbackActive = (pathOverride_ == UnifiedMemoryPathOverride::ForceStagedFallback),
        .activeFrameSlotIndex = activeSlotIndex_,
        .steadyStateTransferBufferAllocations = 0U,
        .totalTransferBufferAllocationsSinceInitialization = totalTransferBufferAllocationsSinceInitialization_,
        .totalRingAllocatedGpuBytes = totalRingAllocatedGpuBytes_,
        .completedFrameCount = completedFrameCount_,
    };
}

void UnifiedMemoryUploadRing::finishFrameUploadSubmission(bool wasSubmitted,
                                                          SDL_GPUFence* ownedCompletionFence) noexcept {
    if (gpuDevice_ == nullptr || activeFrameEpochDepth_ == 0U) {
        if (gpuDevice_ != nullptr && ownedCompletionFence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice_, ownedCompletionFence);
        }
        return;
    }
    --activeFrameEpochDepth_;
    if (activeFrameEpochDepth_ > 0U) {
        // Nested epoch exit: preserve recorded cursorBytes and retired buffers until the outermost epoch finishes.
        if (ownedCompletionFence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice_, ownedCompletionFence);
        }
        return;
    }

    UnifiedMemoryFrameRingSlot& slot = slots_[activeSlotIndex_];
    unmapSlotIfMapped(slot);
    if (wasSubmitted) {
        if (slot.completionFence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice_, slot.completionFence);
            slot.completionFence = nullptr;
        }
        if (ownedCompletionFence != nullptr) {
            slot.completionFence = ownedCompletionFence;
        } else if (slot.cursorBytes > 0U || !slot.retiredTransferBuffers.empty()) {
            slot.submittedWithoutFence = true;
        }
        ++completedFrameCount_;
    } else {
        if (!slot.submittedWithoutFence) {
            slot.cursorBytes = 0U;
            activeSlotTouchedInEpoch_ = false;
            releaseSlotRetiredBuffers(slot);
        }
        if (ownedCompletionFence != nullptr) {
            SDL_ReleaseGPUFence(gpuDevice_, ownedCompletionFence);
        }
    }

    activeFrameTelemetry_.unifiedMemoryActive = isUnifiedFastPathActive();
    activeFrameTelemetry_.forcedStagedFallbackActive =
        (pathOverride_ == UnifiedMemoryPathOverride::ForceStagedFallback);
    activeFrameTelemetry_.activeFrameSlotIndex = activeSlotIndex_;
    activeFrameTelemetry_.totalTransferBufferAllocationsSinceInitialization =
        totalTransferBufferAllocationsSinceInitialization_;
    activeFrameTelemetry_.totalRingAllocatedGpuBytes = totalRingAllocatedGpuBytes_;
    activeFrameTelemetry_.completedFrameCount = completedFrameCount_;
    lastCompletedFrameTelemetry_ = activeFrameTelemetry_;
}

void UnifiedMemoryUploadRing::markActiveSlotSubmittedWithoutFence() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    UnifiedMemoryFrameRingSlot& slot = slots_[activeSlotIndex_];
    if (slot.cursorBytes > 0U || !slot.retiredTransferBuffers.empty()) {
        slot.submittedWithoutFence = true;
    }
}

std::size_t UnifiedMemoryUploadRing::pendingRetiredTransferBufferCount() const noexcept {
    std::size_t retiredCount = 0U;
    for (const UnifiedMemoryFrameRingSlot& slot : slots_) {
        retiredCount += slot.retiredTransferBuffers.size();
    }
    return retiredCount;
}

UnifiedMemoryUploadTelemetry UnifiedMemoryUploadRing::currentFrameTelemetry() const noexcept {
    UnifiedMemoryUploadTelemetry snapshot = activeFrameTelemetry_;
    snapshot.unifiedMemoryActive = isUnifiedFastPathActive();
    snapshot.forcedStagedFallbackActive = (pathOverride_ == UnifiedMemoryPathOverride::ForceStagedFallback);
    snapshot.activeFrameSlotIndex = activeSlotIndex_;
    snapshot.totalTransferBufferAllocationsSinceInitialization = totalTransferBufferAllocationsSinceInitialization_;
    snapshot.totalRingAllocatedGpuBytes = totalRingAllocatedGpuBytes_;
    snapshot.completedFrameCount = completedFrameCount_;
    return snapshot;
}

void UnifiedMemoryUploadRing::recordElidedIdenticalBufferUpload(std::uint32_t byteCount) noexcept {
    ++activeFrameTelemetry_.elidedIdenticalUploadsThisFrame;
    ++activeFrameTelemetry_.coalescedCopyPassesSavedThisFrame;
    activeFrameTelemetry_.copyPassBytesSavedThisFrame += static_cast<std::uint64_t>(byteCount);
}

void UnifiedMemoryUploadRing::recordDirectStagingBytesSaved(std::uint32_t byteCount) noexcept {
    if (isUnifiedFastPathActive()) {
        activeFrameTelemetry_.copyPassBytesSavedThisFrame += static_cast<std::uint64_t>(byteCount);
    }
}

} // namespace derivean::render::unifiedMemory
