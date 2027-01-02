#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"

#include <cstdint>
#include <type_traits>

namespace derivean::engine::slotMap {

// Tightly packed 8-byte sparse indirection entry mapping a stable handle slotIndex either to its dense element index
// (when generation is odd) or to the next vacant slotIndex in the intrusive free list (when generation is even).
struct SlotMapSparseEntry {
    std::uint32_t denseIndexOrNextFree = invalidSlotIndex;
    std::uint32_t generation = invalidSlotGeneration;
};

static_assert(sizeof(SlotMapSparseEntry) == 8U);
static_assert(alignof(SlotMapSparseEntry) == 4U);
static_assert(std::is_trivially_copyable_v<SlotMapSparseEntry>);

} // namespace derivean::engine::slotMap
