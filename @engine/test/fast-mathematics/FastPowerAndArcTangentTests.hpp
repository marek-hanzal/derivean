#pragma once

#include <bit>
#include <cstdint>

namespace derivean::engine::test {

inline constexpr double maximumAllowedFastMathematicsError = 1.0e-6;

template <class LaneType> [[nodiscard]] inline auto extractFloatingPointBitPattern(LaneType value) noexcept {
    if constexpr (sizeof(LaneType) == 4U) {
        return std::bit_cast<std::uint32_t>(value);
    } else {
        return std::bit_cast<std::uint64_t>(value);
    }
}

[[nodiscard]] bool checkFastPowerAndArcTangent();

} // namespace derivean::engine::test
