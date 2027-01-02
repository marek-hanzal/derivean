#pragma once

#include <algorithm>
#include <cstddef>

namespace derivean::engine::slotMap {

// Computes an overflow-safe geometric growth target (>= 2x current capacity, clamped to maximumCapacity) so pre-reserve
// calls for strong exception safety preserve O(1) amortized insertion instead of degrading to quadratic reallocation.
[[nodiscard]] constexpr std::size_t computeGeometricSlotCapacity(std::size_t currentCapacity,
                                                                 std::size_t requiredCapacity,
                                                                 std::size_t maximumCapacity) noexcept {
    if (requiredCapacity <= currentCapacity) {
        return currentCapacity;
    }
    if (requiredCapacity >= maximumCapacity) {
        return maximumCapacity;
    }
    constexpr std::size_t minimumInitialCapacity = 8U;
    if (currentCapacity == 0U) {
        return std::min(maximumCapacity, std::max(requiredCapacity, minimumInitialCapacity));
    }
    const std::size_t doubledCapacity =
        (currentCapacity >= maximumCapacity / 2U) ? maximumCapacity : (currentCapacity * 2U);
    return std::min(maximumCapacity, std::max(requiredCapacity, doubledCapacity));
}

} // namespace derivean::engine::slotMap
