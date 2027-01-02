#pragma once

#include "concurrency/constant/ConcurrencyConstants.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <limits>
#include <new>
#include <stdexcept>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#endif

namespace derivean::engine::concurrency {

// Architecture-specific spin-wait hint relieving L2 cache-line snoop contention during lock-free CAS/empty retries.
// On Apple Silicon arm64, `yield` executes as a 1-cycle NOP whereas `isb` pauses the load/store pipeline ~15-30 cycles
// (Apple Silicon CPU Optimization Guide, docs/credits.md).
inline void pauseSpinWait() noexcept {
#if defined(__APPLE__) && defined(__aarch64__)
    asm volatile("isb" ::: "memory");
#elif defined(__aarch64__) || defined(__arm__)
    asm volatile("yield" ::: "memory");
#elif defined(__x86_64__) || defined(_M_X64)
    _mm_pause();
#endif
}

namespace detail {

[[nodiscard]] inline std::size_t normalizeRingBufferCapacity(std::size_t minimumCapacity) {
    const std::size_t clamped = std::max(minimumCapacity, minimumRingBufferCapacity);
    constexpr std::size_t maximumPowerOfTwo = std::size_t{1U}
                                              << static_cast<unsigned>(std::numeric_limits<std::size_t>::digits - 1);
    if (clamped > maximumPowerOfTwo) {
        throw std::length_error("Ring buffer capacity exceeds maximum power-of-two size");
    }
    return std::bit_ceil(clamped);
}

template <typename SlotType> [[nodiscard]] constexpr std::size_t computeRingSlotBufferAlignmentBytes() noexcept {
    return std::max(alignof(SlotType), cacheLineAlignmentBytes);
}

template <typename SlotType> [[nodiscard]] SlotType* allocateAlignedRingSlots(std::size_t slotCount) {
    if (slotCount > std::numeric_limits<std::size_t>::max() / sizeof(SlotType)) {
        throw std::bad_array_new_length();
    }
    const std::size_t alignmentBytes = computeRingSlotBufferAlignmentBytes<SlotType>();
    void* rawMemory = ::operator new(slotCount * sizeof(SlotType), std::align_val_t{alignmentBytes});
    return static_cast<SlotType*>(rawMemory);
}

template <typename SlotType> inline void deallocateAlignedRingSlots(SlotType* slots) noexcept {
    if (slots == nullptr) {
        return;
    }
    const std::size_t alignmentBytes = computeRingSlotBufferAlignmentBytes<SlotType>();
    ::operator delete(static_cast<void*>(slots), std::align_val_t{alignmentBytes});
}

} // namespace detail
} // namespace derivean::engine::concurrency
