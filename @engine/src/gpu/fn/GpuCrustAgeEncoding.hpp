#pragma once

#include "gpu/type/GpuPlanetMantleLayerState.hpp"

#include <array>
#include <cmath>

namespace derivean::engine::gpu {

inline std::array<std::uint32_t, 4> packGpuCrustAgeSeconds(double seconds) noexcept {
    if (!(seconds > 0.0)) {
        return {};
    }
    if (seconds >= 0x1p64) {
        return {0xFFFFFFFFU, 0xFFFFFFFFU, 0xFFFFFFFFU, 0U};
    }

    double wholeSeconds = 0.0;
    const double fractionalSeconds = std::modf(seconds, &wholeSeconds);
    const auto wholeSecondsWord = static_cast<std::uint64_t>(wholeSeconds);
    return {
        static_cast<std::uint32_t>(wholeSecondsWord >> 32U),
        static_cast<std::uint32_t>(wholeSecondsWord),
        static_cast<std::uint32_t>(fractionalSeconds * 0x1p32),
        0U,
    };
}

inline double readGpuPlanetCrustAgeSeconds(const GpuPlanetMantleLayerState& layer) noexcept {
    return static_cast<double>(layer.crustAgeWholeSecondsHigh) * 0x1p32 +
        (static_cast<double>(layer.crustAgeWholeSecondsLow) +
         static_cast<double>(layer.crustAgeFractionalSeconds) * 0x1p-32);
}

} // namespace derivean::engine::gpu
