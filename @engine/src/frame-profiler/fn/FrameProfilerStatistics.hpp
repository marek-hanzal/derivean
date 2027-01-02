#pragma once

#include "frame-profiler/schema/FrameProfilerZoneSummary.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::frameProfiler {

[[nodiscard]] inline double sanitizeNonNegativeMilliseconds(double valueMilliseconds) noexcept {
    return (std::isfinite(valueMilliseconds) && valueMilliseconds > 0.0) ? valueMilliseconds : 0.0;
}

// Nearest-rank empirical quantile (Hyndman & Fan 1996, Definition 1; docs/credits.md) over pre-sorted samples.
template <typename SampleType>
[[nodiscard]] inline SampleType evaluateNearestRankPercentileSorted(std::span<const SampleType> sortedValues,
                                                                    double percentileFraction) noexcept {
    const std::size_t sampleCount = sortedValues.size();
    if (sampleCount == 0U) {
        return SampleType{0};
    }
    const double clampedFraction = std::clamp(percentileFraction, 0.0, 1.0);
    const auto rank = static_cast<std::size_t>(std::ceil(clampedFraction * static_cast<double>(sampleCount)));
    const std::size_t selectedIndex = std::min(sampleCount - 1U, rank > 0U ? (rank - 1U) : 0U);
    return sortedValues[selectedIndex];
}

// Deterministic ordering for top-N CPU/GPU profiler zones: descending p99, then last frame, then p50, then identifier.
inline void sortFrameProfilerZoneSummaries(std::span<FrameProfilerZoneSummary> zoneSummaries) noexcept {
    std::sort(zoneSummaries.begin(), zoneSummaries.end(),
              [](const FrameProfilerZoneSummary& left, const FrameProfilerZoneSummary& right) noexcept {
                  if (left.ninetyNinthPercentileMilliseconds != right.ninetyNinthPercentileMilliseconds) {
                      return left.ninetyNinthPercentileMilliseconds > right.ninetyNinthPercentileMilliseconds;
                  }
                  if (left.lastFrameMilliseconds != right.lastFrameMilliseconds) {
                      return left.lastFrameMilliseconds > right.lastFrameMilliseconds;
                  }
                  if (left.fiftiethPercentileMilliseconds != right.fiftiethPercentileMilliseconds) {
                      return left.fiftiethPercentileMilliseconds > right.fiftiethPercentileMilliseconds;
                  }
                  return left.zoneIdentifier.value < right.zoneIdentifier.value;
              });
}

// Computes normalized WorkQueue utilization in [0.0, 1.0] combining completed worker time and in-flight worker threads.
[[nodiscard]] inline double computeWorkQueueUtilization(std::uint64_t activeWorkerNanoseconds,
                                                        std::uint64_t frameDurationNanoseconds,
                                                        std::uint32_t workerThreadCapacity,
                                                        std::uint32_t inFlightThreadCount) noexcept {
    const std::uint32_t effectiveCapacity = std::max<std::uint32_t>(1U, workerThreadCapacity);
    double completedUtilization = 0.0;
    if (frameDurationNanoseconds > 0U && activeWorkerNanoseconds > 0U) {
        const double totalCapacityNanoseconds =
            static_cast<double>(frameDurationNanoseconds) * static_cast<double>(effectiveCapacity);
        completedUtilization = static_cast<double>(activeWorkerNanoseconds) / totalCapacityNanoseconds;
    }
    const double inFlightUtilization =
        static_cast<double>(inFlightThreadCount) / static_cast<double>(effectiveCapacity);
    return std::clamp(std::max(completedUtilization, inFlightUtilization), 0.0, 1.0);
}

} // namespace derivean::engine::frameProfiler
