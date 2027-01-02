#pragma once

#include "slot-map/constant/SlotMapConstants.hpp"

#include <cstdint>
#include <type_traits>

namespace derivean::engine::slotMap {

// Contiguous 8-byte intrusive doubly-linked recency node indexed by a SlotMap's stable sparse slotIndex, enabling O(1)
// touch/eviction without heap-allocated std::list nodes while keeping live payloads densely packed for linear scans.
struct LeastRecentlyUsedSlotLink {
    std::uint32_t previousSlotIndex = invalidSlotIndex;
    std::uint32_t nextSlotIndex = invalidSlotIndex;
};

static_assert(sizeof(LeastRecentlyUsedSlotLink) == 8U);
static_assert(alignof(LeastRecentlyUsedSlotLink) == 4U);
static_assert(std::is_trivially_copyable_v<LeastRecentlyUsedSlotLink>);

} // namespace derivean::engine::slotMap
