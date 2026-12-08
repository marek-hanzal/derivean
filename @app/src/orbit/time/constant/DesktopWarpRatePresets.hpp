#pragma once

#include "orbit/time/type/DesktopWarpRatePreset.hpp"

#include <array>

namespace derivean::application::orbit {

inline constexpr double secondsPerDay = 86400.0;
inline constexpr double secondsPerJulianYear = 365.25 * secondsPerDay;

inline constexpr std::array<DesktopWarpRatePreset, 9> desktopWarpRatePresets = {{
    {"warp-1x", 0.0},
    {"warp-1d", secondsPerDay},
    {"warp-1mo", secondsPerJulianYear / 12.0},
    {"warp-1y", secondsPerJulianYear},
    {"warp-10y", 10.0 * secondsPerJulianYear},
    {"warp-100y", 100.0 * secondsPerJulianYear},
    {"warp-1ky", 1000.0 * secondsPerJulianYear},
    {"warp-100ky", 100000.0 * secondsPerJulianYear},
    {"warp-1My", 1000000.0 * secondsPerJulianYear},
}};

} // namespace derivean::application::orbit
