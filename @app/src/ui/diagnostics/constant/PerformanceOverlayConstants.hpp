#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::application::ui {

inline constexpr std::size_t performanceOverlaySampleCapacity = 120U;
inline constexpr std::uint64_t performanceOverlayRefreshIntervalNanoseconds = 150'000'000ULL;
inline constexpr double performanceOverlayIdleGapThresholdMilliseconds = 500.0;
inline constexpr double performanceOverlayMinimumFrameTimeMilliseconds = 0.01;

} // namespace derivean::application::ui
