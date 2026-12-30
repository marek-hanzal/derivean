#pragma once

#include <cstdint>

namespace derivean::application::ui {

inline constexpr double deepTimeEstimateExponentialMovingAverageAlpha = 0.10;
inline constexpr std::uint32_t deepTimeEstimateWarmUpSampleThreshold = 4U;
inline constexpr double deepTimeEstimateDisplayThrottleIntervalSeconds = 0.75;
inline constexpr double deepTimeEstimateOutlierCeilingMultiplier = 4.0;
inline constexpr double deepTimeEstimateMinimumOutlierCeilingSeconds = 60.0;
inline constexpr double deepTimeEstimateSleepGapIgnoreThresholdSeconds = 120.0;
inline constexpr std::uint64_t deepTimeEstimateMaximumBatchSteps = 64U;

} // namespace derivean::application::ui
