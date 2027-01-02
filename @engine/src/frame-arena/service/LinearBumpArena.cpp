#include "frame-arena/service/LinearBumpArena.hpp"

#include <new>

namespace derivean::engine::frameArena {

LinearBumpArena::LinearBumpArena(std::size_t capacityBytes)
    : LinearBumpArena(FrameArenaConfiguration{.capacityBytes = capacityBytes, .allowHeapFallbackOnOverflow = true}) {
}

LinearBumpArena::LinearBumpArena(const FrameArenaConfiguration& configuration)
    : capacityBytes_(configuration.capacityBytes),
      allowHeapFallbackOnOverflow_(configuration.allowHeapFallbackOnOverflow) {
    if (capacityBytes_ > 0U) {
        buffer_ = static_cast<std::byte*>(
            ::operator new(capacityBytes_, std::align_val_t{frameArenaCacheLineAlignmentBytes}));
        baseAddress_ = reinterpret_cast<std::uintptr_t>(buffer_);
    }
}

LinearBumpArena::~LinearBumpArena() noexcept {
    if (buffer_ != nullptr) {
        ::operator delete(buffer_, std::align_val_t{frameArenaCacheLineAlignmentBytes});
        buffer_ = nullptr;
        baseAddress_ = 0U;
        capacityBytes_ = 0U;
    }
}

void* LinearBumpArena::tryAllocateBytes(std::size_t byteCount, std::size_t alignmentBytes) noexcept {
    if (buffer_ == nullptr || capacityBytes_ == 0U) {
        return nullptr;
    }
    const std::size_t effectiveByteCount = byteCount > 0U ? byteCount : 1U;
    const std::size_t currentOffset = currentOffsetBytes_.load(std::memory_order_relaxed);
    std::size_t alignedOffset = 0U;
    std::size_t nextOffset = 0U;
    if (!tryComputeAlignedAllocationOffset(baseAddress_, currentOffset, effectiveByteCount, alignmentBytes,
                                           capacityBytes_, alignedOffset, nextOffset)) {
        return nullptr;
    }
    currentOffsetBytes_.store(nextOffset, std::memory_order_relaxed);
    const std::size_t previousPeak = peakUsedBytes_.load(std::memory_order_relaxed);
    if (nextOffset > previousPeak) {
        peakUsedBytes_.store(nextOffset, std::memory_order_relaxed);
    }
    allocationCount_.store(allocationCount_.load(std::memory_order_relaxed) + 1U, std::memory_order_relaxed);
    return buffer_ + alignedOffset;
}

FrameArenaCheckpoint LinearBumpArena::captureCheckpoint() const noexcept {
    return FrameArenaCheckpoint{
        .offsetBytes = currentOffsetBytes_.load(std::memory_order_relaxed),
        .generation = generation_.load(std::memory_order_relaxed),
    };
}

bool LinearBumpArena::rewindToCheckpoint(const FrameArenaCheckpoint& checkpoint) noexcept {
    const std::uint64_t currentGeneration = generation_.load(std::memory_order_relaxed);
    const std::size_t currentOffset = currentOffsetBytes_.load(std::memory_order_relaxed);
    if (checkpoint.generation != currentGeneration || checkpoint.offsetBytes > currentOffset) {
        return false;
    }
    currentOffsetBytes_.store(checkpoint.offsetBytes, std::memory_order_relaxed);
    return true;
}

void LinearBumpArena::reset() noexcept {
    currentOffsetBytes_.store(0U, std::memory_order_relaxed);
    resetCount_.store(resetCount_.load(std::memory_order_relaxed) + 1U, std::memory_order_relaxed);
    generation_.store(generation_.load(std::memory_order_relaxed) + 1U, std::memory_order_relaxed);
}

void LinearBumpArena::recordOverflowFallback(std::size_t byteCount) noexcept {
    overflowFallbackCount_.store(overflowFallbackCount_.load(std::memory_order_relaxed) + 1U,
                                 std::memory_order_relaxed);
    overflowFallbackBytes_.store(overflowFallbackBytes_.load(std::memory_order_relaxed) + byteCount,
                                 std::memory_order_relaxed);
}

void LinearBumpArena::resetPeakStatistics() noexcept {
    peakUsedBytes_.store(currentOffsetBytes_.load(std::memory_order_relaxed), std::memory_order_relaxed);
}

FrameArenaStatistics LinearBumpArena::statistics() const noexcept {
    return FrameArenaStatistics{
        .capacityBytes = capacityBytes_,
        .usedBytes = currentOffsetBytes_.load(std::memory_order_relaxed),
        .peakUsedBytes = peakUsedBytes_.load(std::memory_order_relaxed),
        .allocationCount = allocationCount_.load(std::memory_order_relaxed),
        .resetCount = resetCount_.load(std::memory_order_relaxed),
        .overflowFallbackCount = overflowFallbackCount_.load(std::memory_order_relaxed),
        .overflowFallbackBytes = overflowFallbackBytes_.load(std::memory_order_relaxed),
        .generation = generation_.load(std::memory_order_relaxed),
    };
}

} // namespace derivean::engine::frameArena
