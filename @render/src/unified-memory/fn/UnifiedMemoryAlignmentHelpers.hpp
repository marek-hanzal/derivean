#pragma once

#include "unified-memory/constant/UnifiedMemoryConstants.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace derivean::render::unifiedMemory {

// Compares two tightly packed trivially-copyable GPU uniform records word-by-word so read-only buffer upload elision
// preserves exact IEEE-754 bit patterns (including signed zeros and NaN payloads).
template <typename UniformRecord>
[[nodiscard]] constexpr bool areGpuUniformWordsBitwiseIdentical(const UniformRecord& leftRecord,
                                                                const UniformRecord& rightRecord) noexcept {
    static_assert(std::is_trivially_copyable_v<UniformRecord>);
    static_assert((sizeof(UniformRecord) % sizeof(std::uint32_t)) == 0U);
    using WordArray = std::array<std::uint32_t, sizeof(UniformRecord) / sizeof(std::uint32_t)>;
    return std::bit_cast<WordArray>(leftRecord) == std::bit_cast<WordArray>(rightRecord);
}

// Aligns a byte offset upward to a power-of-two alignment boundary, returning false on uint32 overflow.
[[nodiscard]] constexpr bool tryAlignUpBytes(std::uint32_t valueBytes, std::uint32_t alignmentBytes,
                                             std::uint32_t& alignedBytesOut) noexcept {
    const std::uint32_t safeAlignment =
        (alignmentBytes == 0U || !std::has_single_bit(alignmentBytes)) ? 1U : alignmentBytes;
    const std::uint32_t remainderMask = safeAlignment - 1U;
    if (valueBytes > std::numeric_limits<std::uint32_t>::max() - remainderMask) {
        alignedBytesOut = 0U;
        return false;
    }
    alignedBytesOut = (valueBytes + remainderMask) & ~remainderMask;
    return true;
}

// Computes the next geometric power-of-two ring slot capacity covering requiredBytes up to the configured hard cap.
[[nodiscard]] constexpr std::uint32_t computeRequiredRingSlotCapacityBytes(std::uint32_t currentCapacityBytes,
                                                                           std::uint32_t requiredBytes) noexcept {
    if (requiredBytes > unifiedMemoryMaximumSlotCapacityBytes) {
        return 0U;
    }
    const std::uint32_t floorBytes =
        std::max({currentCapacityBytes, unifiedMemoryInitialSlotCapacityBytes, requiredBytes});
    if (floorBytes >= unifiedMemoryMaximumSlotCapacityBytes) {
        return unifiedMemoryMaximumSlotCapacityBytes;
    }
    return std::min(std::bit_ceil(floorBytes), unifiedMemoryMaximumSlotCapacityBytes);
}

// Checks whether allocating byteCount at alignedOffsetBytes fits inside capacityBytes without wrapping uint32.
[[nodiscard]] constexpr bool fitsWithinRingSlotCapacity(std::uint32_t alignedOffsetBytes, std::uint32_t byteCount,
                                                        std::uint32_t capacityBytes) noexcept {
    return alignedOffsetBytes <= capacityBytes && byteCount <= (capacityBytes - alignedOffsetBytes);
}

} // namespace derivean::render::unifiedMemory
