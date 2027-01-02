#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"

#include <cstdint>
#include <limits>

namespace derivean::engine::slotMap {

// Generational slot state transitions (odd = occupied, non-zero even = vacant/reusable, zero = null or retired).
// See Deutsch (2017, WG21 P0661R0) and Frykholm (2014, Bitsquid Data-Oriented Entity System) in docs/credits.md.
[[nodiscard]] constexpr bool isOccupiedSlotGeneration(std::uint32_t generation) noexcept {
    return (generation & slotGenerationOccupiedBitMask) == slotGenerationOccupiedBitMask;
}

[[nodiscard]] constexpr bool isVacantReusableSlotGeneration(std::uint32_t generation) noexcept {
    return generation != invalidSlotGeneration && (generation & slotGenerationOccupiedBitMask) == 0U;
}

[[nodiscard]] constexpr bool isRetiredSlotGeneration(std::uint32_t generation) noexcept {
    return generation == invalidSlotGeneration;
}

[[nodiscard]] constexpr std::uint32_t advanceSlotGenerationOnAcquire(std::uint32_t currentGeneration) noexcept {
    if (currentGeneration == invalidSlotGeneration) {
        return initialOccupiedSlotGeneration;
    }
    return currentGeneration + 1U;
}

[[nodiscard]] constexpr std::uint32_t advanceSlotGenerationOnRelease(std::uint32_t occupiedGeneration) noexcept {
    if (occupiedGeneration == std::numeric_limits<std::uint32_t>::max()) {
        // Retire the slot permanently at generation saturation so stale handles can never alias after wraparound.
        return invalidSlotGeneration;
    }
    return occupiedGeneration + 1U;
}

[[nodiscard]] constexpr std::uint64_t packSlotHandleUnsigned64(std::uint32_t slotIndex,
                                                               std::uint32_t generation) noexcept {
    if (generation == invalidSlotGeneration) {
        return 0ULL;
    }
    return (static_cast<std::uint64_t>(generation) << 32U) | static_cast<std::uint64_t>(slotIndex);
}

[[nodiscard]] constexpr std::uint32_t unpackSlotHandleIndex(std::uint64_t packedHandle) noexcept {
    return static_cast<std::uint32_t>(packedHandle & 0xFFFFFFFFULL);
}

[[nodiscard]] constexpr std::uint32_t unpackSlotHandleGeneration(std::uint64_t packedHandle) noexcept {
    return static_cast<std::uint32_t>(packedHandle >> 32U);
}

} // namespace derivean::engine::slotMap
