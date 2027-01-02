#pragma once

#include <cstdint>
#include <limits>

namespace derivean::engine::slotMap {

// Sentinel index reserved for empty intrusive free-list and recency-list links.
inline constexpr std::uint32_t invalidSlotIndex = std::numeric_limits<std::uint32_t>::max();

// Reserved generation value denoting a null handle or a permanently retired sparse slot.
inline constexpr std::uint32_t invalidSlotGeneration = 0U;

// First valid generation assigned when a fresh sparse slot is acquired (odd generations denote occupied slots).
inline constexpr std::uint32_t initialOccupiedSlotGeneration = 1U;

// Least significant bit of generation encodes occupancy: odd = occupied, even = vacant (or retired when zero).
inline constexpr std::uint32_t slotGenerationOccupiedBitMask = 1U;

// Maximum number of sparse slots addressable without colliding with invalidSlotIndex.
inline constexpr std::uint32_t maximumSlotMapCapacity = invalidSlotIndex;

} // namespace derivean::engine::slotMap
