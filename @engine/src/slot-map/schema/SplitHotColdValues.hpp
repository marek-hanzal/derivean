#pragma once

namespace derivean::engine::slotMap {

// Paired hot and cold payloads returned when extracting a live entry from SplitHotColdSlotMap.
template <typename HotValueType, typename ColdValueType> struct SplitHotColdValues {
    HotValueType hot{};
    ColdValueType cold{};
};

} // namespace derivean::engine::slotMap
