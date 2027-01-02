#pragma once

#include "frame-arena/constant/FrameArenaConstants.hpp"
#include "frame-arena/fn/FrameArenaAlignment.hpp"
#include "frame-arena/schema/FrameArenaCheckpoint.hpp"
#include "frame-arena/schema/FrameArenaConfiguration.hpp"
#include "frame-arena/schema/FrameArenaStatistics.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <span>
#include <type_traits>

namespace derivean::engine::frameArena {

// Single-owner contiguous linear bump-pointer arena (Hanson 1990; ISO C++23 std::pmr::monotonic_buffer_resource).
// Allocations advance one offset with zero locks or atomic RMW instructions; end-of-frame reset rewinds offset to 0 in
// O(1). Relaxed single-writer atomic fields keep cross-thread statistics reads free of data races.
class alignas(frameArenaCacheLineAlignmentBytes) LinearBumpArena final {
  public:
    explicit LinearBumpArena(std::size_t capacityBytes = defaultMainThreadFrameArenaCapacityBytes);
    explicit LinearBumpArena(const FrameArenaConfiguration& configuration);
    ~LinearBumpArena() noexcept;

    LinearBumpArena(const LinearBumpArena&) = delete;
    LinearBumpArena& operator=(const LinearBumpArena&) = delete;
    LinearBumpArena(LinearBumpArena&&) = delete;
    LinearBumpArena& operator=(LinearBumpArena&&) = delete;

    // Allocates an aligned region from the contiguous slab or returns nullptr if capacity is exhausted or alignment is
    // invalid. A zero-byte request still reserves one aligned byte inside the slab so returned pointers stay uniquely
    // owned by ownsPointer().
    [[nodiscard]] void* tryAllocateBytes(
        std::size_t byteCount, std::size_t alignmentBytes = defaultFrameArenaAllocationAlignmentBytes) noexcept;

    template <typename ElementType>
    [[nodiscard]] ElementType* tryAllocateUninitializedArray(std::size_t elementCount) noexcept {
        if (elementCount == 0U) {
            return nullptr;
        }
        if (elementCount > std::numeric_limits<std::size_t>::max() / sizeof(ElementType)) {
            return nullptr;
        }
        void* allocatedBytes = tryAllocateBytes(elementCount * sizeof(ElementType), alignof(ElementType));
        return static_cast<ElementType*>(allocatedBytes);
    }

    template <typename ElementType>
        requires(std::is_trivially_default_constructible_v<ElementType> && std::is_trivially_copyable_v<ElementType>)
    [[nodiscard]] std::span<ElementType> tryAllocateZeroedSpan(std::size_t elementCount) noexcept {
        if (elementCount == 0U) {
            return {};
        }
        ElementType* elements = tryAllocateUninitializedArray<ElementType>(elementCount);
        if (elements == nullptr) {
            return {};
        }
        std::memset(elements, 0, elementCount * sizeof(ElementType));
        return std::span<ElementType>(elements, elementCount);
    }

    template <typename ElementType>
        requires(std::is_trivially_copyable_v<ElementType>)
    [[nodiscard]] std::span<ElementType> tryAllocateFilledSpan(std::size_t elementCount,
                                                               const ElementType& initialValue) noexcept {
        if (elementCount == 0U) {
            return {};
        }
        ElementType* elements = tryAllocateUninitializedArray<ElementType>(elementCount);
        if (elements == nullptr) {
            return {};
        }
        std::fill_n(elements, elementCount, initialValue);
        return std::span<ElementType>(elements, elementCount);
    }

    [[nodiscard]] FrameArenaCheckpoint captureCheckpoint() const noexcept;
    bool rewindToCheckpoint(const FrameArenaCheckpoint& checkpoint) noexcept;
    void reset() noexcept;

    [[nodiscard]] bool ownsPointer(const void* candidatePointer) const noexcept {
        return pointerBelongsToAddressRange(candidatePointer, buffer_, capacityBytes_);
    }

    void recordOverflowFallback(std::size_t byteCount) noexcept;
    void resetPeakStatistics() noexcept;

    [[nodiscard]] std::size_t capacityBytes() const noexcept {
        return capacityBytes_;
    }

    [[nodiscard]] std::size_t usedBytes() const noexcept {
        return currentOffsetBytes_.load(std::memory_order_relaxed);
    }

    [[nodiscard]] std::size_t remainingBytes() const noexcept {
        const std::size_t used = usedBytes();
        return used <= capacityBytes_ ? (capacityBytes_ - used) : 0U;
    }

    [[nodiscard]] bool allowHeapFallbackOnOverflow() const noexcept {
        return allowHeapFallbackOnOverflow_;
    }

    [[nodiscard]] FrameArenaStatistics statistics() const noexcept;

  private:
    static_assert(std::atomic<std::size_t>::is_always_lock_free);
    static_assert(std::atomic<std::uint64_t>::is_always_lock_free);

    std::byte* buffer_ = nullptr;
    std::uintptr_t baseAddress_ = 0U;
    std::size_t capacityBytes_ = 0U;
    bool allowHeapFallbackOnOverflow_ = true;
    std::atomic<std::size_t> currentOffsetBytes_{0U};
    std::atomic<std::size_t> peakUsedBytes_{0U};
    std::atomic<std::uint64_t> allocationCount_{0U};
    std::atomic<std::uint64_t> resetCount_{0U};
    std::atomic<std::uint64_t> overflowFallbackCount_{0U};
    std::atomic<std::uint64_t> overflowFallbackBytes_{0U};
    std::atomic<std::uint64_t> generation_{1U};
};

} // namespace derivean::engine::frameArena
